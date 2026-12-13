#include "engine/particle_collision.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace piz {
namespace {

[[nodiscard]] double inverse_mass(const Particle& particle) noexcept {
    if (particle.is_static) return 0.0;
    return 1.0 / particle.mass;
}

[[nodiscard]] double dot(const Vector2& a, const Vector2& b) noexcept {
    return a.x * b.x + a.y * b.y;
}

[[nodiscard]] bool same_state(const Particle& a, const Particle& b) noexcept {
    return a.position.x == b.position.x && a.position.y == b.position.y &&
           a.velocity.x == b.velocity.x && a.velocity.y == b.velocity.y &&
           a.accumulated_force.x == b.accumulated_force.x &&
           a.accumulated_force.y == b.accumulated_force.y &&
           a.mass == b.mass && a.radius == b.radius &&
           a.is_static == b.is_static;
}

} // namespace

bool ParticleCollisionPipeline2D::solve(
    std::vector<Particle>& particles,
    std::vector<ParticleContact2D>& contacts,
    double restitution,
    double friction,
    double correction_percent,
    double penetration_slop) const {
    contacts.clear();
    if (!std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0 ||
        !std::isfinite(friction) || friction < 0.0 ||
        !std::isfinite(correction_percent) ||
        correction_percent < 0.0 || correction_percent > 1.0 ||
        !std::isfinite(penetration_slop) || penetration_slop < 0.0 ||
        particles.size() > static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max())) {
        no_contact_snapshot_valid_ = false;
        return false;
    }

    // An unchanged frame with no prior contacts cannot create a new overlap.
    // This is a cheap O(n) scan that avoids rebuilding and sorting the grid
    // for stationary particle clouds (a common low-CPU workload).
    bool unchanged = no_contact_snapshot_valid_ &&
                     no_contact_snapshot_.size() == particles.size();
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& particle = particles[i];
        if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
            !particle.accumulated_force.is_finite() ||
            !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
            !std::isfinite(particle.radius) || particle.radius <= 0.0 ||
            !std::isfinite(inverse_mass(particle))) {
            no_contact_snapshot_valid_ = false;
            return false;
        }
        if (unchanged && !same_state(particle, no_contact_snapshot_[i]))
            unchanged = false;
    }
    if (unchanged) return true;
    no_contact_snapshot_valid_ = false;

    auto& proxies = proxies_scratch_;
    proxies.clear();
    proxies.reserve(particles.size());
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& particle = particles[i];
        const Vector2 extent{particle.radius, particle.radius};
        const Aabb2D bounds{particle.position - extent, particle.position + extent};
        if (!is_valid(bounds)) return false;
        proxies.push_back({static_cast<std::uint32_t>(i + 1), bounds});
    }

    auto& pairs = pairs_scratch_;
    pairs.clear();
    if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_)) {
        contacts.clear();
        no_contact_snapshot_valid_ = false;
        return false;
    }

    // Gather the complete contact set from the same pre-solve configuration.
    // Response is deliberately deferred to the second pass so an early pair
    // cannot erase a later pair from this fixed step's contact list.
    for (const auto& pair : pairs) {
        if (pair.first == 0 || pair.second == 0 ||
            pair.first > particles.size() || pair.second > particles.size()) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }
        const auto& particle_a = particles[static_cast<std::size_t>(pair.first - 1)];
        const auto& particle_b = particles[static_cast<std::size_t>(pair.second - 1)];
        const Vector2 delta = particle_b.position - particle_a.position;
        const double distance = std::hypot(delta.x, delta.y);
        const double combined_radius = particle_a.radius + particle_b.radius;
        if (!std::isfinite(distance) || !std::isfinite(combined_radius)) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }
        if (distance >= combined_radius) continue;

        const double inverse_sum =
            inverse_mass(particle_a) + inverse_mass(particle_b);
        if (!std::isfinite(inverse_sum)) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }
        if (inverse_sum <= 0.0) continue;

        const Vector2 normal = distance > 1e-12
            ? delta / distance : Vector2{1.0, 0.0};
        const double penetration = combined_radius - distance;
        const Vector2 contact_point =
            particle_a.position + normal * (particle_a.radius - penetration * 0.5);
        contacts.push_back({pair.first, pair.second, contact_point, normal, penetration});
    }

    // Resolve the fixed contact set in deterministic ID order.
    for (const auto& contact : contacts) {
        auto& a = particles[static_cast<std::size_t>(contact.particle_a - 1)];
        auto& b = particles[static_cast<std::size_t>(contact.particle_b - 1)];
        const double inv_a = inverse_mass(a);
        const double inv_b = inverse_mass(b);
        const double inverse_sum = inv_a + inv_b;
        if (!std::isfinite(inverse_sum) || inverse_sum <= 0.0) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }

        const Vector2 current_delta = b.position - a.position;
        const double current_distance =
            std::hypot(current_delta.x, current_delta.y);
        if (!std::isfinite(current_distance)) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }
        const double current_penetration =
            a.radius + b.radius - current_distance;
        if (current_penetration > penetration_slop) {
            const double correction_depth = current_penetration - penetration_slop;
            const double correction_magnitude =
                correction_depth * correction_percent / inverse_sum;
            const Vector2 correction = contact.normal * correction_magnitude;
            a.position = a.position - correction * inv_a;
            b.position += correction * inv_b;
        }

        const Vector2 relative_velocity = b.velocity - a.velocity;
        const double normal_speed = dot(relative_velocity, contact.normal);
        double normal_impulse_magnitude = 0.0;
        if (normal_speed < 0.0) {
            normal_impulse_magnitude =
                -(1.0 + restitution) * normal_speed / inverse_sum;
            const Vector2 impulse = contact.normal * normal_impulse_magnitude;
            a.velocity = a.velocity - impulse * inv_a;
            b.velocity += impulse * inv_b;
        }

        if (friction > 0.0 && normal_impulse_magnitude > 0.0) {
            const Vector2 post_normal_relative = b.velocity - a.velocity;
            Vector2 tangent = post_normal_relative -
                contact.normal * dot(post_normal_relative, contact.normal);
            const double tangent_length = std::hypot(tangent.x, tangent.y);
            if (tangent_length > 1e-12) {
                tangent = tangent / tangent_length;
                double tangent_impulse =
                    -dot(post_normal_relative, tangent) / inverse_sum;
                const double maximum_friction = friction * normal_impulse_magnitude;
                if (!std::isfinite(maximum_friction)) {
                    contacts.clear();
                    no_contact_snapshot_valid_ = false;
                    return false;
                }
                tangent_impulse = std::clamp(
                    tangent_impulse, -maximum_friction, maximum_friction);
                const Vector2 friction_impulse = tangent * tangent_impulse;
                a.velocity = a.velocity - friction_impulse * inv_a;
                b.velocity += friction_impulse * inv_b;
            }
        }

        if (!a.position.is_finite() || !b.position.is_finite() ||
            !a.velocity.is_finite() || !b.velocity.is_finite()) {
            contacts.clear();
            no_contact_snapshot_valid_ = false;
            return false;
        }
    }
    if (contacts.empty()) {
        no_contact_snapshot_.assign(particles.begin(), particles.end());
        no_contact_snapshot_valid_ = true;
    }
    return true;
}

} // namespace piz

namespace piz {
namespace {

[[nodiscard]] double rigid_inverse_mass(const RigidBody2D& body) noexcept {
    return !body.is_static && std::isfinite(body.mass) && body.mass > 0.0
        ? 1.0 / body.mass : 0.0;
}

[[nodiscard]] double rigid_inverse_inertia(const RigidBody2D& body) noexcept {
    return !body.is_static && std::isfinite(body.moment_of_inertia) &&
           body.moment_of_inertia > 0.0 ? 1.0 / body.moment_of_inertia : 0.0;
}

[[nodiscard]] double particle_rigid_cross(const Vector2& a, const Vector2& b) noexcept {
    return a.x * b.y - a.y * b.x;
}

[[nodiscard]] Vector2 rotate_local_to_world(
    const Vector2& value, double angle) noexcept {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    return {c * value.x - s * value.y, s * value.x + c * value.y};
}

[[nodiscard]] Vector2 rigid_velocity_at_point(
    const RigidBody2D& body, const Vector2& point) noexcept {
    const Vector2 offset = point - body.position;
    return body.velocity + Vector2{
        -body.angular_velocity * offset.y,
        body.angular_velocity * offset.x};
}

[[nodiscard]] bool circle_obb_contact(
    const Particle& particle, const RigidBody2D& body,
    const Vector2& half_extents, double angle,
    ParticleRigidContact2D& contact,
    std::uint32_t particle_id, std::uint32_t body_id) noexcept {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const Vector2 relative = particle.position - body.position;
    const Vector2 local_center{
        c * relative.x + s * relative.y,
        -s * relative.x + c * relative.y};
    const Vector2 closest{
        std::clamp(local_center.x, -half_extents.x, half_extents.x),
        std::clamp(local_center.y, -half_extents.y, half_extents.y)};
    const Vector2 toward_box = closest - local_center;
    const double distance = std::hypot(toward_box.x, toward_box.y);
    if (!std::isfinite(distance)) return false;

    Vector2 local_normal{};
    Vector2 local_contact{};
    double penetration = 0.0;
    if (distance > 1e-12) {
        if (distance >= particle.radius) return false;
        local_normal = toward_box / distance;
        penetration = particle.radius - distance;
        local_contact = local_center +
            local_normal * ((distance + particle.radius) * 0.5);
    } else {
        // The circle center is inside the box. Choose the nearest face and
        // direct the impulse so the particle is expelled through that face.
        const double to_x_face = half_extents.x - std::abs(local_center.x);
        const double to_y_face = half_extents.y - std::abs(local_center.y);
        Vector2 face_normal{};
        double face_distance = 0.0;
        if (to_x_face <= to_y_face) {
            face_normal = {local_center.x >= 0.0 ? 1.0 : -1.0, 0.0};
            face_distance = to_x_face;
        } else {
            face_normal = {0.0, local_center.y >= 0.0 ? 1.0 : -1.0};
            face_distance = to_y_face;
        }
        local_normal = face_normal * -1.0;
        penetration = particle.radius + face_distance;
        local_contact = local_center +
            face_normal * ((face_distance + particle.radius) * 0.5);
    }

    contact.particle_id = particle_id;
    contact.rigid_body_id = body_id;
    contact.normal = rotate_local_to_world(local_normal, angle);
    contact.point = body.position + rotate_local_to_world(local_contact, angle);
    contact.penetration = penetration;
    return contact.normal.is_finite() && contact.point.is_finite() &&
           std::isfinite(contact.penetration) && contact.penetration > 0.0;
}

} // namespace

bool ParticleCollisionPipeline2D::solve_against_rigid_bodies(
    std::vector<Particle>& particles,
    const std::vector<CollisionBody2D>& rigid_bodies,
    std::vector<ParticleRigidContact2D>& contacts,
    double restitution,
    double friction,
    double correction_percent,
    double penetration_slop) const {
    contacts.clear();
    const auto fail = [this, &contacts]() noexcept {
        contacts.clear();
        no_contact_particle_rigid_snapshot_valid_ = false;
        return false;
    };
    const std::size_t maximum_id =
        static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max());
    if (particles.size() > maximum_id ||
        rigid_bodies.size() > maximum_id - particles.size() ||
        !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0 ||
        !std::isfinite(friction) || friction < 0.0 ||
        !std::isfinite(correction_percent) || correction_percent < 0.0 ||
        correction_percent > 1.0 || !std::isfinite(penetration_slop) ||
        penetration_slop < 0.0)
        return fail();

    // No mixed pairs can exist if either side is empty. Avoid building a
    // redundant grid over only rigid bodies or only particles each fixed step.
    if (particles.empty() || rigid_bodies.empty()) {
        no_contact_particle_rigid_snapshot_valid_ = false;
        return true;
    }

    // A contact-free unchanged scene cannot create a new circle/OBB overlap.
    // Validate and compare the collision-relevant state in O(n) before
    // rebuilding and sorting the broadphase grid on every fixed step.
    bool unchanged = no_contact_particle_rigid_snapshot_valid_ &&
        no_contact_particle_rigid_particles_snapshot_.size() == particles.size() &&
        no_contact_particle_rigid_bodies_snapshot_.size() == rigid_bodies.size();
    if (unchanged) {
        for (std::size_t i = 0; i < particles.size(); ++i) {
            const auto& particle = particles[i];
            if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
                !particle.accumulated_force.is_finite() ||
                !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
                !std::isfinite(particle.radius) || particle.radius <= 0.0 ||
                !std::isfinite(inverse_mass(particle))) return fail();
            if (!same_state(particle, no_contact_particle_rigid_particles_snapshot_[i]))
                unchanged = false;
        }
        for (std::size_t i = 0; i < rigid_bodies.size(); ++i) {
            const auto& entry = rigid_bodies[i];
            const auto& snapshot = no_contact_particle_rigid_bodies_snapshot_[i];
            if (entry.body == nullptr || !entry.half_extents.is_finite() ||
                entry.half_extents.x <= 0.0 || entry.half_extents.y <= 0.0 ||
                !std::isfinite(entry.angle_radians) ||
                !entry.body->position.is_finite() || !entry.body->velocity.is_finite() ||
                !entry.body->accumulated_force.is_finite() ||
                !std::isfinite(entry.body->angular_velocity) ||
                !std::isfinite(entry.body->accumulated_torque) ||
                (!entry.body->is_static &&
                 (!std::isfinite(entry.body->mass) || entry.body->mass <= 0.0 ||
                  !std::isfinite(entry.body->moment_of_inertia) ||
                  entry.body->moment_of_inertia <= 0.0)) ||
                !std::isfinite(rigid_inverse_mass(*entry.body)) ||
                !std::isfinite(rigid_inverse_inertia(*entry.body)))
                return fail();
            if (entry.body != snapshot.body ||
                entry.body->position.x != snapshot.position.x ||
                entry.body->position.y != snapshot.position.y ||
                entry.body->velocity.x != snapshot.velocity.x ||
                entry.body->velocity.y != snapshot.velocity.y ||
                entry.body->accumulated_force.x != snapshot.accumulated_force.x ||
                entry.body->accumulated_force.y != snapshot.accumulated_force.y ||
                entry.half_extents.x != snapshot.half_extents.x ||
                entry.half_extents.y != snapshot.half_extents.y ||
                entry.angle_radians != snapshot.angle_radians ||
                entry.body->angular_velocity != snapshot.angular_velocity ||
                entry.body->mass != snapshot.mass ||
                entry.body->moment_of_inertia != snapshot.moment_of_inertia ||
                entry.body->accumulated_torque != snapshot.accumulated_torque ||
                entry.body->is_static != snapshot.is_static)
                unchanged = false;
        }
        if (unchanged) return true;
    }
    no_contact_particle_rigid_snapshot_valid_ = false;

    auto& proxies = particle_rigid_proxies_scratch_;
    proxies.clear();
    proxies.reserve(particles.size() + rigid_bodies.size());

    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& particle = particles[i];
        if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
            !particle.accumulated_force.is_finite() ||
            !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
            !std::isfinite(particle.radius) || particle.radius <= 0.0 ||
            !std::isfinite(inverse_mass(particle)))
            return fail();
        const Vector2 extent{particle.radius, particle.radius};
        const Aabb2D bounds{particle.position - extent, particle.position + extent};
        if (!is_valid(bounds)) return fail();
        proxies.push_back({static_cast<std::uint32_t>(i + 1), bounds});
    }

    for (std::size_t i = 0; i < rigid_bodies.size(); ++i) {
        const auto& entry = rigid_bodies[i];
        if (entry.body == nullptr || !entry.half_extents.is_finite() ||
            entry.half_extents.x <= 0.0 || entry.half_extents.y <= 0.0 ||
            !std::isfinite(entry.angle_radians) ||
            !entry.body->position.is_finite() || !entry.body->velocity.is_finite() ||
            !std::isfinite(entry.body->angular_velocity) ||
            (!entry.body->is_static &&
             (!std::isfinite(entry.body->mass) || entry.body->mass <= 0.0 ||
              !std::isfinite(entry.body->moment_of_inertia) ||
              entry.body->moment_of_inertia <= 0.0)) ||
            !std::isfinite(rigid_inverse_mass(*entry.body)) ||
            !std::isfinite(rigid_inverse_inertia(*entry.body)))
            return fail();
        const double c = std::abs(std::cos(entry.angle_radians));
        const double s = std::abs(std::sin(entry.angle_radians));
        const Vector2 world_half{
            c * entry.half_extents.x + s * entry.half_extents.y,
            s * entry.half_extents.x + c * entry.half_extents.y};
        const Aabb2D bounds{
            entry.body->position - world_half,
            entry.body->position + world_half};
        if (!is_valid(bounds)) return fail();
        const auto id = static_cast<std::uint32_t>(particles.size() + i + 1);
        proxies.push_back({id, bounds});
    }

    auto& pairs = particle_rigid_pairs_scratch_;
    pairs.clear();
    if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_))
        return fail();
    contacts.reserve(pairs.size());

    // Gather all circle/OBB contacts before changing any body or particle state.
    for (const auto& pair : pairs) {
        // IDs [1, particle_count] belong to particles; the following
        // range belongs to rigid bodies. Ignore rigid-rigid broadphase pairs.
        if (pair.first == 0 || pair.first > particles.size() ||
            pair.second <= particles.size() ||
            pair.second > particles.size() + rigid_bodies.size())
            continue;
        const std::size_t particle_index =
            static_cast<std::size_t>(pair.first - 1);
        const std::size_t body_index =
            static_cast<std::size_t>(pair.second) - particles.size() - 1;
        if (particle_index >= particles.size() || body_index >= rigid_bodies.size())
            return fail();

        const auto& entry = rigid_bodies[body_index];
        ParticleRigidContact2D contact;
        if (circle_obb_contact(
                particles[particle_index], *entry.body,
                entry.half_extents, entry.angle_radians,
                contact, pair.first,
                static_cast<std::uint32_t>(body_index + 1))) {
            const double inverse_sum =
                inverse_mass(particles[particle_index]) +
                rigid_inverse_mass(*entry.body);
            if (!std::isfinite(inverse_sum)) return fail();
            if (inverse_sum > 0.0) contacts.push_back(contact);
        }
    }

    // Apply mass-weighted separation, normal impulse, and Coulomb friction.
    // Particle IDs and rigid-body IDs are both stable insertion-order indices.
    for (const auto& contact : contacts) {
        auto& particle = particles[static_cast<std::size_t>(contact.particle_id - 1)];
        const auto& entry = rigid_bodies[
            static_cast<std::size_t>(contact.rigid_body_id - 1)];
        auto& body = *entry.body;
        const double inverse_particle = inverse_mass(particle);
        const double inverse_body = rigid_inverse_mass(body);
        const double inverse_inertia = rigid_inverse_inertia(body);
        const double inverse_sum = inverse_particle + inverse_body;
        if (!std::isfinite(inverse_sum) || inverse_sum <= 0.0) return fail();

        const double correction_depth =
            std::max(contact.penetration - penetration_slop, 0.0);
        if (correction_depth > 0.0 && correction_percent > 0.0) {
            const double magnitude =
                correction_percent * correction_depth / inverse_sum;
            const Vector2 correction = contact.normal * magnitude;
            particle.position = particle.position - correction * inverse_particle;
            body.position += correction * inverse_body;
        }

        const Vector2 body_radius = contact.point - body.position;
        const Vector2 relative_velocity =
            rigid_velocity_at_point(body, contact.point) - particle.velocity;
        const double normal_speed = dot(relative_velocity, contact.normal);
        double normal_impulse_magnitude = 0.0;
        if (normal_speed < 0.0) {
            const double radius_cross_normal = particle_rigid_cross(body_radius, contact.normal);
            const double denominator = inverse_sum +
                radius_cross_normal * radius_cross_normal * inverse_inertia;
            if (!std::isfinite(denominator) || denominator <= 0.0) return fail();
            normal_impulse_magnitude =
                -(1.0 + restitution) * normal_speed / denominator;
            const Vector2 impulse = contact.normal * normal_impulse_magnitude;
            particle.velocity = particle.velocity - impulse * inverse_particle;
            body.velocity += impulse * inverse_body;
            body.angular_velocity +=
                particle_rigid_cross(body_radius, impulse) * inverse_inertia;
        }

        if (friction > 0.0 && normal_impulse_magnitude > 0.0) {
            const Vector2 post_normal_relative =
                rigid_velocity_at_point(body, contact.point) - particle.velocity;
            Vector2 tangent = post_normal_relative -
                contact.normal * dot(post_normal_relative, contact.normal);
            const double tangent_length = std::hypot(tangent.x, tangent.y);
            if (tangent_length > 1e-12) {
                tangent = tangent / tangent_length;
                const double radius_cross_tangent = particle_rigid_cross(body_radius, tangent);
                const double denominator = inverse_sum +
                    radius_cross_tangent * radius_cross_tangent * inverse_inertia;
                if (!std::isfinite(denominator) || denominator <= 0.0) return fail();
                double tangent_impulse =
                    -dot(post_normal_relative, tangent) / denominator;
                const double maximum_friction =
                    friction * normal_impulse_magnitude;
                if (!std::isfinite(maximum_friction)) return fail();
                tangent_impulse = std::clamp(
                    tangent_impulse, -maximum_friction, maximum_friction);
                const Vector2 impulse = tangent * tangent_impulse;
                particle.velocity = particle.velocity - impulse * inverse_particle;
                body.velocity += impulse * inverse_body;
                body.angular_velocity += particle_rigid_cross(body_radius, impulse) * inverse_inertia;
            }
        }

        if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
            !body.position.is_finite() || !body.velocity.is_finite() ||
            !std::isfinite(body.angular_velocity))
            return fail();
    }
    if (contacts.empty()) {
        no_contact_particle_rigid_particles_snapshot_.assign(
            particles.begin(), particles.end());
        no_contact_particle_rigid_bodies_snapshot_.clear();
        no_contact_particle_rigid_bodies_snapshot_.reserve(rigid_bodies.size());
        for (const auto& entry : rigid_bodies) {
            const auto& body = *entry.body;
            no_contact_particle_rigid_bodies_snapshot_.push_back({
                entry.body, body.position, body.velocity, body.accumulated_force,
                entry.half_extents, entry.angle_radians, body.angular_velocity,
                body.mass, body.moment_of_inertia, body.accumulated_torque,
                body.is_static});
        }
        no_contact_particle_rigid_snapshot_valid_ = true;
    }
    return true;
}

} // namespace piz
