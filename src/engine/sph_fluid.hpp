#pragma once

#include "engine/broadphase.hpp"
#include "engine/particle_collision.hpp"
#include "engine/vector2.hpp"

#include <cstddef>
#include <vector>

namespace piz {

struct SphFluidSettings2D {
    double smoothing_length{0.5};
    double boundary_particle_radius{0.1};
    double rest_density{0.1};
    double pressure_stiffness{1.0};
    double viscosity{0.02};
    Vector2 gravity{0.0, -9.80665};
};

struct SphFluidParticle2D {
    Vector2 position{};
    Vector2 velocity{};
    double mass{0.05};
    double density{0.0};
    double pressure{0.0};
};

// CPU reference implementation of a 2D weakly-compressible SPH fluid.
// Neighbor discovery uses the same deterministic uniform-grid broadphase as
// the rigid-body and particle collision paths.
class SphFluid2D {
public:
    explicit SphFluid2D(SphFluidSettings2D settings = {});

    [[nodiscard]] bool set_settings(const SphFluidSettings2D& settings);

    SphFluidParticle2D& add_particle(const SphFluidParticle2D& particle = {});
    void clear() noexcept;
    [[nodiscard]] bool step(double delta_seconds);
    [[nodiscard]] bool resolve_rigid_boundaries(
        const std::vector<CollisionBody2D>& rigid_bodies,
        double restitution = 0.0, double friction = 0.5);

    [[nodiscard]] const std::vector<SphFluidParticle2D>& particles() const noexcept {
        return particles_;
    }
    [[nodiscard]] std::vector<SphFluidParticle2D>& particles() noexcept {
        return particles_;
    }
    [[nodiscard]] const SphFluidSettings2D& settings() const noexcept {
        return settings_;
    }
    [[nodiscard]] std::size_t last_candidate_pair_count() const noexcept {
        return last_candidate_pair_count_;
    }
    [[nodiscard]] std::size_t last_neighbor_pair_count() const noexcept {
        return last_neighbor_pair_count_;
    }
    [[nodiscard]] const std::vector<ParticleRigidContact2D>& boundary_contacts() const noexcept {
        return boundary_contacts_;
    }

private:
    SphFluidSettings2D settings_;
    UniformGridBroadphase2D broadphase_;
    ParticleCollisionPipeline2D boundary_collision_pipeline_;
    std::vector<SphFluidParticle2D> particles_;
    std::vector<Particle> boundary_particles_scratch_;
    std::vector<RigidBody2D> boundary_rigid_bodies_scratch_;
    std::vector<CollisionBody2D> boundary_shapes_scratch_;
    std::vector<ParticleRigidContact2D> boundary_contacts_;

    // Retained scratch buffers limit allocator churn on low-core CPUs.
    // A fluid instance is single-threaded and must not be stepped concurrently.
    BroadphaseWorkspace2D broadphase_workspace_;
    std::vector<BroadphaseProxy2D> proxies_scratch_;
    std::vector<BroadphasePair2D> pairs_scratch_;
    std::vector<double> density_scratch_;
    std::vector<double> pressure_scratch_;
    std::vector<Vector2> force_scratch_;
    std::vector<Vector2> next_position_scratch_;
    std::vector<Vector2> next_velocity_scratch_;

    std::size_t last_candidate_pair_count_{0};
    std::size_t last_neighbor_pair_count_{0};
};

} // namespace piz
