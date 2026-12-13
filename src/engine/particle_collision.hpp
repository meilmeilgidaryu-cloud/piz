#pragma once

#include "engine/broadphase.hpp"
#include "engine/collision_pipeline.hpp"
#include "engine/particle.hpp"

#include <cstdint>
#include <vector>

namespace piz {

struct ParticleContact2D {
    std::uint32_t particle_a{0};
    std::uint32_t particle_b{0};
    Vector2 point{};
    Vector2 normal{};
    double penetration{0.0};
};

struct ParticleRigidContact2D {
    std::uint32_t particle_id{0};
    std::uint32_t rigid_body_id{0};
    Vector2 point{};
    Vector2 normal{};
    double penetration{0.0};
};

struct ParticleRigidBodySnapshot2D {
    const RigidBody2D* body{nullptr};
    Vector2 position{};
    Vector2 velocity{};
    Vector2 accumulated_force{};
    Vector2 half_extents{};
    double angle_radians{0.0};
    double angular_velocity{0.0};
    double mass{1.0};
    double moment_of_inertia{1.0};
    double accumulated_torque{0.0};
    bool is_static{false};
};

class ParticleCollisionPipeline2D {
public:
    explicit ParticleCollisionPipeline2D(double cell_size = 1.0,
                                          std::size_t max_cells_per_particle = 4096) noexcept
        : broadphase_(cell_size, max_cells_per_particle) {}

    [[nodiscard]] bool solve(std::vector<Particle>& particles,
                             std::vector<ParticleContact2D>& contacts,
                             double restitution = 0.0,
                             double friction = 0.5,
                             double correction_percent = 0.8,
                             double penetration_slop = 0.001) const;

    [[nodiscard]] bool solve_against_rigid_bodies(
        std::vector<Particle>& particles,
        const std::vector<CollisionBody2D>& rigid_bodies,
        std::vector<ParticleRigidContact2D>& contacts,
        double restitution = 0.0,
        double friction = 0.5,
        double correction_percent = 0.8,
        double penetration_slop = 0.001) const;

private:
    UniformGridBroadphase2D broadphase_;
    // Retained storage avoids repeated allocations in the fixed-step particle path.
    // Like the rigid-body pipeline, an instance is single-threaded/non-reentrant.
    mutable BroadphaseWorkspace2D broadphase_workspace_;
    mutable std::vector<BroadphaseProxy2D> proxies_scratch_;
    mutable std::vector<BroadphasePair2D> pairs_scratch_;
    mutable std::vector<Particle> no_contact_snapshot_;
    mutable bool no_contact_snapshot_valid_{false};
    mutable std::vector<BroadphaseProxy2D> particle_rigid_proxies_scratch_;
    mutable std::vector<BroadphasePair2D> particle_rigid_pairs_scratch_;
    mutable std::vector<Particle> no_contact_particle_rigid_particles_snapshot_;
    mutable std::vector<ParticleRigidBodySnapshot2D> no_contact_particle_rigid_bodies_snapshot_;
    mutable bool no_contact_particle_rigid_snapshot_valid_{false};
};

} // namespace piz
