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
