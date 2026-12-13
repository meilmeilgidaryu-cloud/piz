#pragma once

#include "engine/collision_pipeline.hpp"
#include "engine/particle.hpp"
#include "engine/particle_collision.hpp"
#include "engine/sph_fluid.hpp"
#include "engine/wave_field.hpp"

#include <cstddef>
#include <vector>

namespace piz {

struct SimulationSettings {
    double fixed_time_step{1.0 / 120.0};
    Vector2 gravity{0.0, -9.80665};
    std::size_t max_substeps{16};
    double restitution{0.0};
    double friction{0.5};
};

class Simulation {
public:
    explicit Simulation(SimulationSettings settings = {});

    Particle& add_particle(const Particle& particle = {});
    RigidBody2D& add_rigid_body(const RigidBody2D& body = {},
                               Vector2 half_extents = {0.5, 0.5});
    void clear() noexcept;
    void advance(double frame_delta_seconds);
    void step();

    [[nodiscard]] const std::vector<Particle>& particles() const noexcept { return particles_; }
    [[nodiscard]] const std::vector<ParticleContact2D>& particle_collision_contacts() const noexcept {
        return particle_collision_contacts_;
    }
    [[nodiscard]] const std::vector<ParticleRigidContact2D>& particle_rigid_collision_contacts() const noexcept {
        return particle_rigid_collision_contacts_;
    }
    [[nodiscard]] bool last_particle_collision_step_succeeded() const noexcept {
        return last_particle_collision_step_succeeded_;
    }
    [[nodiscard]] SphFluid2D& sph_fluid() noexcept { return sph_fluid_; }
    [[nodiscard]] const SphFluid2D& sph_fluid() const noexcept { return sph_fluid_; }
    [[nodiscard]] bool last_fluid_step_succeeded() const noexcept {
        return last_fluid_step_succeeded_;
    }
    [[nodiscard]] WaveField2D& wave_field() noexcept { return wave_field_; }
    [[nodiscard]] const WaveField2D& wave_field() const noexcept { return wave_field_; }
    [[nodiscard]] bool last_wave_step_succeeded() const noexcept {
        return last_wave_step_succeeded_;
    }
    [[nodiscard]] const std::vector<RigidBody2D>& rigid_bodies() const noexcept {
        return rigid_bodies_;
    }
    [[nodiscard]] std::vector<RigidBody2D>& rigid_bodies() noexcept {
        return rigid_bodies_;
    }
    [[nodiscard]] const std::vector<Vector2>& rigid_body_half_extents() const noexcept {
        return rigid_body_half_extents_;
    }
    [[nodiscard]] const std::vector<CollisionContact2D>& collision_contacts() const noexcept {
        return collision_contacts_;
    }
    [[nodiscard]] bool last_collision_step_succeeded() const noexcept {
        return last_collision_step_succeeded_;
    }
    [[nodiscard]] const SimulationSettings& settings() const noexcept { return settings_; }
    [[nodiscard]] double simulated_time() const noexcept { return simulated_time_; }
    [[nodiscard]] double dropped_time_seconds() const noexcept { return dropped_time_seconds_; }
    [[nodiscard]] std::size_t total_steps() const noexcept { return total_steps_; }
    [[nodiscard]] double interpolation_alpha() const noexcept;

private:
    SimulationSettings settings_;
    std::vector<Particle> particles_;
    ParticleCollisionPipeline2D particle_collision_pipeline_;
    SphFluid2D sph_fluid_;
    WaveField2D wave_field_;
    std::vector<ParticleContact2D> particle_collision_contacts_;
    std::vector<ParticleRigidContact2D> particle_rigid_collision_contacts_;
    std::vector<RigidBody2D> rigid_bodies_;
    std::vector<Vector2> rigid_body_half_extents_;
    CollisionPipeline2D collision_pipeline_;
    std::vector<CollisionContact2D> collision_contacts_;
    // Retain per-step scratch capacity to avoid repeated heap allocations.
    std::vector<Aabb2D> previous_bounds_scratch_;
    std::vector<double> previous_angles_scratch_;
    std::vector<CollisionBody2D> collision_bodies_scratch_;
    bool last_collision_step_succeeded_{true};
    bool last_particle_collision_step_succeeded_{true};
    bool last_fluid_step_succeeded_{true};
    bool last_wave_step_succeeded_{true};
    double accumulator_{0.0};
    double simulated_time_{0.0};
    double dropped_time_seconds_{0.0};
    std::size_t total_steps_{0};
};

} // namespace piz
