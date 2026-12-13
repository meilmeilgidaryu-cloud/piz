#include "engine/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace piz {

Simulation::Simulation(SimulationSettings settings) : settings_(settings) {
    if (!std::isfinite(settings_.fixed_time_step) || settings_.fixed_time_step <= 0.0)
        throw std::invalid_argument("fixed_time_step must be finite and greater than zero");
    if (!settings_.gravity.is_finite())
        throw std::invalid_argument("gravity must contain finite values");
    if (settings_.max_substeps == 0)
        throw std::invalid_argument("max_substeps must be greater than zero");
    if (!std::isfinite(settings_.restitution) || settings_.restitution < 0.0 ||
        settings_.restitution > 1.0)
        throw std::invalid_argument("restitution must be finite and in [0, 1]");
    if (!std::isfinite(settings_.friction) || settings_.friction < 0.0)
        throw std::invalid_argument("friction must be finite and non-negative");
}

Particle& Simulation::add_particle(const Particle& particle) {
    if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
        !particle.accumulated_force.is_finite() ||
        !std::isfinite(particle.mass) || particle.mass <= 0.0 ||
        !std::isfinite(particle.radius) || particle.radius <= 0.0 ||
        particles_.size() >= static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max()))
        throw std::invalid_argument("particle state, mass and radius must be valid");
    particles_.push_back(particle);
    return particles_.back();
}

RigidBody2D& Simulation::add_rigid_body(const RigidBody2D& body,
                                        Vector2 half_extents) {
    if (!body.position.is_finite() || !body.velocity.is_finite() ||
        !std::isfinite(body.angle_radians) || !std::isfinite(body.angular_velocity) ||
        !body.accumulated_force.is_finite() || !std::isfinite(body.accumulated_torque) ||
        !half_extents.is_finite() || half_extents.x <= 0.0 || half_extents.y <= 0.0 ||
        (!body.is_static && (!std::isfinite(body.mass) || body.mass <= 0.0 ||
                            !std::isfinite(body.moment_of_inertia) ||
                            body.moment_of_inertia <= 0.0)) ||
        rigid_bodies_.size() >= static_cast<std::size_t>(
            std::numeric_limits<std::uint32_t>::max()))
        throw std::invalid_argument("rigid body state and half extents must be valid");

    rigid_bodies_.push_back(body);
    try {
        rigid_body_half_extents_.push_back(half_extents);
    } catch (...) {
        rigid_bodies_.pop_back();
        throw;
    }
    return rigid_bodies_.back();
}

void Simulation::clear() noexcept {
    particles_.clear();
    sph_fluid_.clear();
    wave_field_.clear();
    last_fluid_step_succeeded_ = true;
    last_wave_step_succeeded_ = true;
    particle_collision_contacts_.clear();
    particle_rigid_collision_contacts_.clear();
    last_particle_collision_step_succeeded_ = true;
    rigid_bodies_.clear();
    rigid_body_half_extents_.clear();
    collision_contacts_.clear();
    last_collision_step_succeeded_ = true;
    accumulator_ = 0.0;
    simulated_time_ = 0.0;
    dropped_time_seconds_ = 0.0;
    total_steps_ = 0;
}

void Simulation::advance(double frame_delta_seconds) {
    if (!std::isfinite(frame_delta_seconds) || frame_delta_seconds <= 0.0) return;

    const double max_frame_delta = settings_.fixed_time_step *
        static_cast<double>(settings_.max_substeps);
    const double accepted_delta = std::min(frame_delta_seconds, max_frame_delta);
    dropped_time_seconds_ += frame_delta_seconds - accepted_delta;
    accumulator_ += accepted_delta;

    std::size_t substeps = 0;
    while (accumulator_ >= settings_.fixed_time_step &&
           substeps < settings_.max_substeps) {
        step();
        accumulator_ -= settings_.fixed_time_step;
        ++substeps;
    }
}

void Simulation::step() {
    // Never expose contacts from an earlier frame if this step fails before detection.
    collision_contacts_.clear();
    particle_collision_contacts_.clear();
    particle_rigid_collision_contacts_.clear();
    for (auto& particle : particles_) {
        if (!particle.is_static)
            particle.apply_force(settings_.gravity * particle.mass);
        particle.integrate(settings_.fixed_time_step);
    }
    last_particle_collision_step_succeeded_ =
        particle_collision_pipeline_.solve(
            particles_, particle_collision_contacts_,
            settings_.restitution, settings_.friction);

    auto& previous_bounds = previous_bounds_scratch_;
    auto& previous_angles = previous_angles_scratch_;
    previous_bounds.clear();
    previous_angles.clear();
    previous_bounds.reserve(rigid_bodies_.size());
    previous_angles.reserve(rigid_bodies_.size());
    for (std::size_t i = 0; i < rigid_bodies_.size(); ++i) {
        const auto& body = rigid_bodies_[i];
        const Vector2 half = rigid_body_half_extents_[i];
        const double c = std::abs(std::cos(body.angle_radians));
        const double s = std::abs(std::sin(body.angle_radians));
        const Vector2 world_half{c * half.x + s * half.y,
                                 s * half.x + c * half.y};
        previous_bounds.push_back({body.position - world_half,
                                   body.position + world_half});
        previous_angles.push_back(body.angle_radians);
    }

    // Integrate forces into velocities first. The CCD scheduler then owns
    // translational position advancement for the complete fixed time step.
    for (auto& body : rigid_bodies_) {
        if (!body.is_static) {
            body.apply_force(settings_.gravity * body.mass);
            body.velocity += body.linear_acceleration() * settings_.fixed_time_step;
            body.angular_velocity +=
                body.angular_acceleration() * settings_.fixed_time_step;
        }
        body.clear_forces();
    }

    auto& collision_bodies = collision_bodies_scratch_;
    collision_bodies.clear();
    collision_bodies.reserve(rigid_bodies_.size());
    for (std::size_t i = 0; i < rigid_bodies_.size(); ++i) {
        const auto& body = rigid_bodies_[i];
        const auto half = rigid_body_half_extents_[i];
        collision_bodies.push_back({
            static_cast<std::uint32_t>(i + 1),
            previous_bounds[i],
            &rigid_bodies_[i],
            half,
            body.angle_radians
        });
    }

    last_collision_step_succeeded_ =
        collision_pipeline_.advance_time_ordered_sweeps(
            collision_bodies, previous_bounds, previous_angles,
            settings_.fixed_time_step, settings_.restitution, settings_.friction);

    if (last_collision_step_succeeded_) {
        for (auto& entry : collision_bodies) {
            const auto half = entry.half_extents;
            const double c = std::abs(std::cos(entry.body->angle_radians));
            const double s = std::abs(std::sin(entry.body->angle_radians));
            const Vector2 world_half{c * half.x + s * half.y,
                                     s * half.x + c * half.y};
            entry.bounds = {entry.body->position - world_half,
                            entry.body->position + world_half};
            entry.angle_radians = entry.body->angle_radians;
        }
        last_collision_step_succeeded_ =
            collision_pipeline_.step(collision_bodies, collision_contacts_, 6,
                                     settings_.restitution, settings_.friction);
    }

    if (last_collision_step_succeeded_ &&
        last_particle_collision_step_succeeded_) {
        last_particle_collision_step_succeeded_ =
            particle_collision_pipeline_.solve_against_rigid_bodies(
                particles_, collision_bodies, particle_rigid_collision_contacts_,
                settings_.restitution, settings_.friction);
    }

    last_collision_step_succeeded_ =
        last_collision_step_succeeded_ && last_particle_collision_step_succeeded_;

    last_fluid_step_succeeded_ = sph_fluid_.step(settings_.fixed_time_step);
    if (last_fluid_step_succeeded_ && last_collision_step_succeeded_) {
        last_fluid_step_succeeded_ = sph_fluid_.resolve_rigid_boundaries(
            collision_bodies, settings_.restitution, settings_.friction);
    } else if (!last_collision_step_succeeded_ &&
               !sph_fluid_.particles().empty() && !rigid_bodies_.empty()) {
        last_fluid_step_succeeded_ = false;
    }

    // The scalar wave field shares the fixed-step clock but remains an
    // independent subsystem with its own CFL stability status.
    last_wave_step_succeeded_ = wave_field_.step(settings_.fixed_time_step);
    simulated_time_ += settings_.fixed_time_step;
    ++total_steps_;
}

double Simulation::interpolation_alpha() const noexcept {
    return accumulator_ / settings_.fixed_time_step;
}

} // namespace piz
