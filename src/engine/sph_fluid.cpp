#include "engine/sph_fluid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace piz {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

[[nodiscard]] bool valid_settings(const SphFluidSettings2D& settings) noexcept {
    return std::isfinite(settings.smoothing_length) &&
           settings.smoothing_length > 0.0 &&
           std::isfinite(settings.boundary_particle_radius) &&
           settings.boundary_particle_radius > 0.0 &&
           std::isfinite(settings.rest_density) &&
           settings.rest_density > 0.0 &&
           std::isfinite(settings.pressure_stiffness) &&
           settings.pressure_stiffness >= 0.0 &&
           std::isfinite(settings.viscosity) &&
           settings.viscosity >= 0.0 &&
           settings.gravity.is_finite();
}

[[nodiscard]] double dot(const Vector2& a, const Vector2& b) noexcept {
    return a.x * b.x + a.y * b.y;
}

} // namespace

SphFluid2D::SphFluid2D(SphFluidSettings2D settings)
    : settings_(settings),
      broadphase_(settings.smoothing_length * 0.5, 4096),
      boundary_collision_pipeline_(settings.smoothing_length) {
    if (!valid_settings(settings_))
        throw std::invalid_argument("SPH settings must be finite and within valid ranges");
    const double h2 = settings_.smoothing_length * settings_.smoothing_length;
    if (!std::isfinite(h2) || h2 <= 0.0)
        throw std::invalid_argument("SPH smoothing length is outside the supported numeric range");
}

SphFluidParticle2D& SphFluid2D::add_particle(const SphFluidParticle2D& particle) {
    if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
        !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
        particles_.size() >= static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max()))
        throw std::invalid_argument("SPH particle state and mass must be valid");
    auto value = particle;
    value.density = 0.0;
    value.pressure = 0.0;
    particles_.push_back(value);
    return particles_.back();
}

bool SphFluid2D::set_settings(const SphFluidSettings2D& settings) {
    if (!valid_settings(settings)) return false;
    const double h2 = settings.smoothing_length * settings.smoothing_length;
    if (!std::isfinite(h2) || h2 <= 0.0) return false;

    settings_ = settings;
    broadphase_ = UniformGridBroadphase2D(settings_.smoothing_length * 0.5, 4096);
    boundary_collision_pipeline_ =
        ParticleCollisionPipeline2D(settings_.smoothing_length);
    boundary_contacts_.clear();
    boundary_particles_scratch_.clear();
    proxies_scratch_.clear();
    pairs_scratch_.clear();
    broadphase_workspace_.ids.clear();
    broadphase_workspace_.entries.clear();
    broadphase_workspace_.overflow.clear();
    density_scratch_.clear();
    pressure_scratch_.clear();
    force_scratch_.clear();
    next_position_scratch_.clear();
    next_velocity_scratch_.clear();
    last_candidate_pair_count_ = 0;
    last_neighbor_pair_count_ = 0;
    for (auto& particle : particles_) {
        particle.density = 0.0;
        particle.pressure = 0.0;
    }
    return true;
}

void SphFluid2D::clear() noexcept {
    particles_.clear();
    boundary_particles_scratch_.clear();
    boundary_rigid_bodies_scratch_.clear();
    boundary_shapes_scratch_.clear();
    boundary_contacts_.clear();
    last_candidate_pair_count_ = 0;
    last_neighbor_pair_count_ = 0;
}

bool SphFluid2D::step(double delta_seconds) {
    boundary_contacts_.clear();
    last_candidate_pair_count_ = 0;
    last_neighbor_pair_count_ = 0;
    if (!std::isfinite(delta_seconds) || delta_seconds <= 0.0 ||
        !valid_settings(settings_) ||
        particles_.size() > static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max()))
        return false;
    if (particles_.empty()) return true;

    const double h = settings_.smoothing_length;
    const double h2 = h * h;
    const double h3 = h2 * h;
    const double h4 = h2 * h2;
    if (!std::isfinite(h2) || !std::isfinite(h3) || !std::isfinite(h4) ||
        h2 <= 0.0 || h3 <= 0.0 || h4 <= 0.0)
        return false;

    const double poly6_zero = 4.0 / (kPi * h2);
    const double spiky_gradient_scale = 30.0 / (kPi * h3);
    const double viscosity_laplacian_scale = 40.0 / (kPi * h4);
    if (!std::isfinite(poly6_zero) || poly6_zero <= 0.0 ||
        !std::isfinite(spiky_gradient_scale) || spiky_gradient_scale <= 0.0 ||
        !std::isfinite(viscosity_laplacian_scale) ||
        viscosity_laplacian_scale <= 0.0)
        return false;

    auto& proxies = proxies_scratch_;
    proxies.clear();
    proxies.reserve(particles_.size());
    const double proxy_half_extent = h * 0.5;
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        const auto& particle = particles_[i];
        if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
            !std::isfinite(particle.mass) || particle.mass <= 0.0)
            return false;
        const Vector2 extent{proxy_half_extent, proxy_half_extent};
        const Aabb2D bounds{
            particle.position - extent, particle.position + extent};
        if (!is_valid(bounds)) return false;
        proxies.push_back({static_cast<std::uint32_t>(i + 1), bounds});
    }

    auto& pairs = pairs_scratch_;
    pairs.clear();
    if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_))
        return false;
    last_candidate_pair_count_ = pairs.size();

    auto& densities = density_scratch_;
    auto& pressures = pressure_scratch_;
    densities.resize(particles_.size());
    pressures.resize(particles_.size());
    auto& forces = force_scratch_;
    forces.resize(particles_.size());
    auto& next_positions = next_position_scratch_;
    auto& next_velocities = next_velocity_scratch_;
    next_positions.resize(particles_.size());
    next_velocities.resize(particles_.size());

    for (std::size_t i = 0; i < particles_.size(); ++i) {
        densities[i] = particles_[i].mass * poly6_zero;
        if (!std::isfinite(densities[i]) || densities[i] <= 0.0)
            return false;
        forces[i] = settings_.gravity * particles_[i].mass;
        if (!forces[i].is_finite()) return false;
    }

    // The density pass completes before pressure or velocity is modified.
    for (const auto& pair : pairs) {
        if (pair.first == 0 || pair.second == 0 ||
            pair.first > particles_.size() || pair.second > particles_.size())
            return false;
        const std::size_t i = static_cast<std::size_t>(pair.first - 1);
        const std::size_t j = static_cast<std::size_t>(pair.second - 1);
        const Vector2 delta = particles_[j].position - particles_[i].position;
        const double distance = std::hypot(delta.x, delta.y);
        if (!std::isfinite(distance)) return false;
        if (distance >= h) continue;

        const double ratio = std::max(1.0 - (distance * distance) / h2, 0.0);
        const double kernel = poly6_zero * ratio * ratio * ratio;
        densities[i] += particles_[j].mass * kernel;
        densities[j] += particles_[i].mass * kernel;
        ++last_neighbor_pair_count_;
    }

    for (std::size_t i = 0; i < particles_.size(); ++i) {
        if (!std::isfinite(densities[i]) || densities[i] <= 0.0)
            return false;
        pressures[i] = settings_.pressure_stiffness *
            std::max(densities[i] - settings_.rest_density, 0.0);
        if (!std::isfinite(pressures[i])) return false;
    }

    // Symmetric pair forces preserve total linear momentum. Pressure uses
    // the 2D spiky-kernel gradient; viscosity uses a positive Laplacian kernel.
    for (const auto& pair : pairs) {
        const std::size_t i = static_cast<std::size_t>(pair.first - 1);
        const std::size_t j = static_cast<std::size_t>(pair.second - 1);
        const Vector2 delta = particles_[j].position - particles_[i].position;
        const double distance = std::hypot(delta.x, delta.y);
        if (distance >= h) continue;

        const double inverse_density_i = 1.0 / densities[i];
        const double inverse_density_j = 1.0 / densities[j];
        const double pressure_term =
            pressures[i] * inverse_density_i * inverse_density_i +
            pressures[j] * inverse_density_j * inverse_density_j;
        if (!std::isfinite(pressure_term)) return false;

        Vector2 pair_force{};
        if (distance > 1e-12 && pressure_term > 0.0) {
            const double kernel_gradient = spiky_gradient_scale *
                (1.0 - distance / h) * (1.0 - distance / h);
            const double magnitude = -particles_[i].mass * particles_[j].mass *
                pressure_term * kernel_gradient;
            pair_force += (delta / distance) * magnitude;
        }

        if (settings_.viscosity > 0.0) {
            const double laplacian = viscosity_laplacian_scale *
                (1.0 - distance / h);
            const double coefficient = settings_.viscosity * laplacian *
                (particles_[i].mass * inverse_density_i) *
                (particles_[j].mass * inverse_density_j);
            const Vector2 viscosity_force =
                (particles_[j].velocity - particles_[i].velocity) * coefficient;
            if (!std::isfinite(coefficient) || !viscosity_force.is_finite())
                return false;
            pair_force += viscosity_force;
        }
        if (!pair_force.is_finite()) return false;
        forces[i] += pair_force;
        forces[j] = forces[j] - pair_force;
        if (!forces[i].is_finite() || !forces[j].is_finite()) return false;
    }

    // Commit only after every next state has passed finite-value checks.
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        const auto& particle = particles_[i];
        const Vector2 acceleration = forces[i] / particle.mass;
        const Vector2 velocity = particle.velocity + acceleration * delta_seconds;
        const Vector2 position = particle.position + velocity * delta_seconds;
        if (!acceleration.is_finite() || !velocity.is_finite() || !position.is_finite())
            return false;
        next_velocities[i] = velocity;
        next_positions[i] = position;
    }

    for (std::size_t i = 0; i < particles_.size(); ++i) {
        particles_[i].density = densities[i];
        particles_[i].pressure = pressures[i];
        particles_[i].velocity = next_velocities[i];
        particles_[i].position = next_positions[i];
    }
    return true;
}

bool SphFluid2D::resolve_rigid_boundaries(
    const std::vector<CollisionBody2D>& rigid_bodies,
    double restitution,
    double friction) {
    boundary_contacts_.clear();
    if (!std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0 ||
        !std::isfinite(friction) || friction < 0.0)
        return false;
    if (particles_.empty() || rigid_bodies.empty()) return true;

    const double boundary_radius = settings_.boundary_particle_radius;
    if (!std::isfinite(boundary_radius) || boundary_radius <= 0.0)
        return false;

    auto& proxies = boundary_particles_scratch_;
    proxies.resize(particles_.size());
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        const auto& source = particles_[i];
        if (!source.position.is_finite() || !source.velocity.is_finite() ||
            !std::isfinite(source.mass) || source.mass <= 0.0)
            return false;
        auto& target = proxies[i];
        target.position = source.position;
        target.velocity = source.velocity;
        target.mass = source.mass;
        target.radius = boundary_radius;
        target.is_static = false;
        target.accumulated_force = {};
    }

    // Work against private copies of the rigid bodies. The mixed collision
    // solver can reject a numerically invalid later contact after resolving an
    // earlier one; committing only after full success keeps the entire fluid /
    // boundary interaction atomic for the caller.
    auto& body_copies = boundary_rigid_bodies_scratch_;
    auto& shape_copies = boundary_shapes_scratch_;
    body_copies.resize(rigid_bodies.size());
    shape_copies.resize(rigid_bodies.size());
    for (std::size_t i = 0; i < rigid_bodies.size(); ++i) {
        if (rigid_bodies[i].body == nullptr) {
            boundary_contacts_.clear();
            return false;
        }
        body_copies[i] = *rigid_bodies[i].body;
        shape_copies[i] = rigid_bodies[i];
        shape_copies[i].body = &body_copies[i];
    }

    if (!boundary_collision_pipeline_.solve_against_rigid_bodies(
            proxies, shape_copies, boundary_contacts_, restitution, friction)) {
        boundary_contacts_.clear();
        return false;
    }

    // Commit all fluid and rigid states together only after every contact passes.
    for (std::size_t i = 0; i < particles_.size(); ++i) {
        particles_[i].position = proxies[i].position;
        particles_[i].velocity = proxies[i].velocity;
    }
    for (std::size_t i = 0; i < rigid_bodies.size(); ++i)
        *rigid_bodies[i].body = body_copies[i];
    return true;
}


} // namespace piz
