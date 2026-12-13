#include "engine/sph_fluid.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

void test_sph_fluid() {
    piz::SphFluidSettings2D pressure_settings;
    pressure_settings.smoothing_length = 1.0;
    pressure_settings.rest_density = 0.1;
    pressure_settings.pressure_stiffness = 0.5;
    pressure_settings.viscosity = 0.0;
    pressure_settings.gravity = {};
    piz::SphFluid2D pressure_fluid(pressure_settings);

    piz::SphFluidParticle2D left;
    left.position = {-0.25, 0.0};
    left.mass = 1.0;
    piz::SphFluidParticle2D right;
    right.position = {0.25, 0.0};
    right.mass = 1.0;
    pressure_fluid.add_particle(left);
    pressure_fluid.add_particle(right);

    if (!pressure_fluid.step(0.001) ||
        pressure_fluid.last_neighbor_pair_count() != 1)
        throw std::runtime_error("SPH solver must discover a nearby fluid pair");
    const auto& pressure_particles = pressure_fluid.particles();
    if (!(pressure_particles[0].density > 0.0) ||
        !(pressure_particles[1].density > 0.0) ||
        !(pressure_particles[0].pressure > 0.0) ||
        !(pressure_particles[1].pressure > 0.0) ||
        !std::isfinite(pressure_particles[0].density) ||
        !std::isfinite(pressure_particles[1].density))
        throw std::runtime_error("SPH density and pressure must remain finite and positive");
    if (!(pressure_particles[0].velocity.x < 0.0) ||
        !(pressure_particles[1].velocity.x > 0.0) ||
        std::abs(pressure_particles[0].velocity.x +
                 pressure_particles[1].velocity.x) > 1e-10 ||
        !(pressure_particles[1].position.x - pressure_particles[0].position.x > 0.5))
        throw std::runtime_error("Symmetric SPH pressure must separate particles and conserve momentum");

    // Viscosity transfers momentum between neighbors and reduces relative speed.
    piz::SphFluidSettings2D viscosity_settings;
    viscosity_settings.smoothing_length = 1.0;
    viscosity_settings.rest_density = 100.0;
    viscosity_settings.pressure_stiffness = 0.0;
    viscosity_settings.viscosity = 1.0;
    viscosity_settings.gravity = {};
    piz::SphFluid2D viscous_fluid(viscosity_settings);
    piz::SphFluidParticle2D moving_left;
    moving_left.position = {-0.25, 0.0};
    moving_left.velocity = {1.0, 0.0};
    moving_left.mass = 1.0;
    piz::SphFluidParticle2D moving_right;
    moving_right.position = {0.25, 0.0};
    moving_right.velocity = {-1.0, 0.0};
    moving_right.mass = 1.0;
    viscous_fluid.add_particle(moving_left);
    viscous_fluid.add_particle(moving_right);
    if (!viscous_fluid.step(0.001))
        throw std::runtime_error("SPH viscosity step must succeed for valid neighbors");
    const auto& viscous_particles = viscous_fluid.particles();
    if (!(viscous_particles[0].velocity.x < 1.0) ||
        !(viscous_particles[1].velocity.x > -1.0) ||
        std::abs(viscous_particles[0].velocity.x +
                 viscous_particles[1].velocity.x) > 1e-10)
        throw std::runtime_error("SPH viscosity must reduce relative velocity and conserve momentum");

    // Broadphase neighbor discovery must match an independent all-pairs
    // smoothing-length check across several cells and separated clusters.
    piz::SphFluidSettings2D neighbor_settings;
    neighbor_settings.smoothing_length = 1.0;
    neighbor_settings.rest_density = 100.0;
    neighbor_settings.pressure_stiffness = 0.0;
    neighbor_settings.viscosity = 0.0;
    neighbor_settings.gravity = {};
    piz::SphFluid2D neighbor_fluid(neighbor_settings);
    const std::vector<piz::Vector2> neighbor_positions{
        {0.0, 0.0}, {0.4, 0.0}, {1.2, 0.0}, {3.0, 0.0}, {3.6, 0.0}};
    std::size_t expected_neighbors = 0;
    for (std::size_t i = 0; i < neighbor_positions.size(); ++i) {
        piz::SphFluidParticle2D particle;
        particle.position = neighbor_positions[i];
        neighbor_fluid.add_particle(particle);
        for (std::size_t j = 0; j < i; ++j) {
            if ((neighbor_positions[i] - neighbor_positions[j]).length() <
                neighbor_settings.smoothing_length)
                ++expected_neighbors;
        }
    }
    if (!neighbor_fluid.step(0.0001) ||
        neighbor_fluid.last_neighbor_pair_count() != expected_neighbors ||
        neighbor_fluid.last_candidate_pair_count() < expected_neighbors)
        throw std::runtime_error(
            "SPH uniform-grid neighbors must match independent all-pairs distance checks");

    // Deterministic randomized neighbor-completeness test across negative
    // coordinates, separated clusters and multiple grid-cell boundaries.
    auto randomized_settings = neighbor_settings;
    randomized_settings.smoothing_length = 0.65;
    piz::SphFluid2D randomized_fluid(randomized_settings);
    std::uint32_t random_state = 0xD1B54A35U;
    const auto next_random = [&random_state]() {
        random_state = random_state * 1664525U + 1013904223U;
        return random_state;
    };
    std::vector<piz::Vector2> randomized_positions;
    randomized_positions.reserve(180);
    for (std::size_t i = 0; i < 180; ++i) {
        const double x = static_cast<double>(next_random() % 8000U) / 100.0 - 40.0;
        const double y = static_cast<double>(next_random() % 8000U) / 100.0 - 40.0;
        const piz::Vector2 position{x, y};
        randomized_positions.push_back(position);
        piz::SphFluidParticle2D particle;
        particle.position = position;
        particle.mass = 0.5 + static_cast<double>(next_random() % 100U) / 100.0;
        randomized_fluid.add_particle(particle);
    }
    std::size_t randomized_expected_neighbors = 0;
    for (std::size_t i = 0; i < randomized_positions.size(); ++i) {
        for (std::size_t j = i + 1; j < randomized_positions.size(); ++j) {
            if ((randomized_positions[j] - randomized_positions[i]).length() <
                randomized_settings.smoothing_length)
                ++randomized_expected_neighbors;
        }
    }
    if (!randomized_fluid.step(1e-5) ||
        randomized_fluid.last_neighbor_pair_count() != randomized_expected_neighbors ||
        randomized_fluid.last_candidate_pair_count() <
            randomized_expected_neighbors)
        throw std::runtime_error(
            "SPH randomized grid neighbors must match independent all-pairs distances");

    // Symmetric pair forces in a three-particle cluster must conserve total
    // linear momentum with both pressure and viscosity enabled.
    auto momentum_settings = pressure_settings;
    momentum_settings.viscosity = 0.25;
    piz::SphFluid2D momentum_fluid(momentum_settings);
    const std::vector<piz::Vector2> cluster_positions{
        {-0.3, 0.0}, {0.0, 0.25}, {0.3, 0.0}};
    const std::vector<piz::Vector2> cluster_velocities{
        {0.4, -0.1}, {-0.2, 0.3}, {0.1, -0.2}};
    const std::vector<double> cluster_masses{1.0, 0.7, 1.3};
    piz::Vector2 momentum_before{};
    for (std::size_t i = 0; i < cluster_positions.size(); ++i) {
        piz::SphFluidParticle2D particle;
        particle.position = cluster_positions[i];
        particle.velocity = cluster_velocities[i];
        particle.mass = cluster_masses[i];
        momentum_before += particle.velocity * particle.mass;
        momentum_fluid.add_particle(particle);
    }
    if (!momentum_fluid.step(0.0001) ||
        momentum_fluid.last_neighbor_pair_count() != 3)
        throw std::runtime_error("SPH three-particle cluster must resolve every pair");
    piz::Vector2 momentum_after{};
    for (const auto& particle : momentum_fluid.particles()) {
        momentum_after += particle.velocity * particle.mass;
        if (!std::isfinite(particle.density) || !std::isfinite(particle.pressure))
            throw std::runtime_error("SPH multi-particle state must remain finite");
    }
    if ((momentum_after - momentum_before).length() > 1e-10)
        throw std::runtime_error(
            "Symmetric SPH pressure and viscosity forces must conserve total momentum");

    // A distant pair is not a fluid neighbor and receives only external gravity.
    piz::SphFluidSettings2D gravity_settings;
    gravity_settings.smoothing_length = 0.5;
    gravity_settings.rest_density = 100.0;
    gravity_settings.pressure_stiffness = 0.0;
    gravity_settings.viscosity = 0.0;
    gravity_settings.gravity = {0.0, -9.81};
    piz::SphFluid2D gravity_fluid(gravity_settings);
    piz::SphFluidParticle2D isolated_a;
    isolated_a.position = {-2.0, 3.0};
    piz::SphFluidParticle2D isolated_b;
    isolated_b.position = {2.0, 3.0};
    gravity_fluid.add_particle(isolated_a);
    gravity_fluid.add_particle(isolated_b);
    if (!gravity_fluid.step(0.01) ||
        gravity_fluid.last_neighbor_pair_count() != 0 ||
        std::abs(gravity_fluid.particles()[0].velocity.y + 0.0981) > 1e-10 ||
        std::abs(gravity_fluid.particles()[0].position.y - 2.999019) > 1e-9)
        throw std::runtime_error("SPH isolated particles must integrate external gravity without false neighbors");

    const auto before_invalid_delta = gravity_fluid.particles()[0].position;
    if (gravity_fluid.step(0.0) ||
        gravity_fluid.step(std::numeric_limits<double>::quiet_NaN()) ||
        (gravity_fluid.particles()[0].position - before_invalid_delta).length() > 0.0)
        throw std::runtime_error("SPH solver must reject invalid timesteps without modifying state");

    // Coincident centers use finite, deterministic kernel values even
    // though the radial pressure gradient is undefined at exactly zero.
    piz::SphFluid2D coincident_fluid(pressure_settings);
    piz::SphFluidParticle2D coincident_a;
    coincident_a.position = {0.0, 0.0};
    coincident_a.velocity = {0.0, 0.5};
    coincident_a.mass = 1.0;
    piz::SphFluidParticle2D coincident_b = coincident_a;
    coincident_b.velocity = {0.0, -0.5};
    coincident_fluid.add_particle(coincident_a);
    coincident_fluid.add_particle(coincident_b);
    if (!coincident_fluid.step(0.001) ||
        coincident_fluid.last_neighbor_pair_count() != 1 ||
        !std::isfinite(coincident_fluid.particles()[0].density) ||
        !std::isfinite(coincident_fluid.particles()[1].density) ||
        !coincident_fluid.particles()[0].position.is_finite() ||
        !coincident_fluid.particles()[1].position.is_finite() ||
        !coincident_fluid.particles()[0].velocity.is_finite() ||
        !coincident_fluid.particles()[1].velocity.is_finite())
        throw std::runtime_error(
            "SPH coincident particles must keep density and integrated state finite");

    // If pressure overflows numerically, the update must fail transactionally:
    // no particle position, velocity, density or pressure may be partially committed.
    auto overflow_settings = pressure_settings;
    overflow_settings.pressure_stiffness =
        std::numeric_limits<double>::max();
    piz::SphFluid2D overflow_fluid(overflow_settings);
    piz::SphFluidParticle2D overflow_left;
    overflow_left.position = {-0.25, 0.0};
    overflow_left.mass = 1.0;
    piz::SphFluidParticle2D overflow_right;
    overflow_right.position = {0.25, 0.0};
    overflow_right.mass = 1.0;
    overflow_fluid.add_particle(overflow_left);
    overflow_fluid.add_particle(overflow_right);
    if (overflow_fluid.step(0.001))
        throw std::runtime_error("SPH pressure overflow must be rejected");
    for (const auto& particle : overflow_fluid.particles()) {
        if (!particle.position.is_finite() || !particle.velocity.is_finite() ||
            particle.density != 0.0 || particle.pressure != 0.0)
            throw std::runtime_error(
                "Failed SPH steps must not partially commit particle state");
    }

    // SPH particles also resolve against static oriented-box boundaries.
    piz::SphFluidSettings2D boundary_settings;
    boundary_settings.gravity = {};
    boundary_settings.pressure_stiffness = 0.0;
    boundary_settings.viscosity = 0.0;
    piz::SphFluid2D boundary_fluid(boundary_settings);
    piz::SphFluidParticle2D boundary_particle;
    boundary_particle.position = {0.0, 0.55};
    boundary_particle.velocity = {0.0, -1.0};
    boundary_particle.mass = 0.05;
    boundary_fluid.add_particle(boundary_particle);
    piz::RigidBody2D boundary_floor;
    boundary_floor.is_static = true;
    const std::vector<piz::CollisionBody2D> boundary_shapes{
        {1, {{-5.0, -0.5}, {5.0, 0.5}}, &boundary_floor, {5.0, 0.5}, 0.0}
    };
    if (!boundary_fluid.step(0.001) ||
        !boundary_fluid.resolve_rigid_boundaries(boundary_shapes, 0.0, 0.0) ||
        boundary_fluid.boundary_contacts().size() != 1 ||
        !(boundary_fluid.particles()[0].position.y > 0.55) ||
        !(boundary_fluid.particles()[0].velocity.y > -1.0))
        throw std::runtime_error(
            "SPH particles must resolve static OBB boundaries and expose contact telemetry");

    // An off-centre SPH boundary impact must transfer momentum and spin
    // to a dynamic OBB through the shared circle/OBB impulse solver.
    piz::SphFluid2D dynamic_boundary_fluid(boundary_settings);
    piz::SphFluidParticle2D dynamic_boundary_particle;
    dynamic_boundary_particle.position = {0.3, 0.55};
    dynamic_boundary_particle.velocity = {0.0, -1.0};
    dynamic_boundary_particle.mass = 0.05;
    dynamic_boundary_fluid.add_particle(dynamic_boundary_particle);
    piz::RigidBody2D dynamic_boundary_body;
    dynamic_boundary_body.mass = 2.0;
    dynamic_boundary_body.moment_of_inertia = 1.0;
    const std::vector<piz::CollisionBody2D> dynamic_boundary_shape{
        {1, {{-0.5, -0.5}, {0.5, 0.5}}, &dynamic_boundary_body,
         {0.5, 0.5}, 0.0}
    };
    const double boundary_momentum_before =
        dynamic_boundary_particle.mass * dynamic_boundary_particle.velocity.y +
        dynamic_boundary_body.mass * dynamic_boundary_body.velocity.y;
    if (!dynamic_boundary_fluid.step(0.001) ||
        !dynamic_boundary_fluid.resolve_rigid_boundaries(
            dynamic_boundary_shape, 0.0, 0.0) ||
        dynamic_boundary_fluid.boundary_contacts().size() != 1 ||
        !(dynamic_boundary_body.velocity.y < 0.0) ||
        std::abs(dynamic_boundary_body.angular_velocity) < 1e-6 ||
        std::abs(dynamic_boundary_fluid.particles()[0].mass *
                     dynamic_boundary_fluid.particles()[0].velocity.y +
                 dynamic_boundary_body.mass * dynamic_boundary_body.velocity.y -
                 boundary_momentum_before) > 1e-8)
        throw std::runtime_error(
            "Off-centre SPH boundary impact must transfer spin and conserve momentum");

    // A later invalid extreme-velocity contact must not leave an earlier
    // dynamic body or any SPH particle partially modified.
    piz::SphFluid2D transactional_boundary_fluid(boundary_settings);
    piz::SphFluidParticle2D valid_boundary_particle;
    valid_boundary_particle.position = {-1.7, 0.55};
    valid_boundary_particle.velocity = {0.0, -1.0};
    valid_boundary_particle.mass = 0.05;
    piz::SphFluidParticle2D overflow_boundary_particle;
    overflow_boundary_particle.position = {2.3, 0.55};
    overflow_boundary_particle.velocity = {
        0.0, -std::numeric_limits<double>::max()};
    overflow_boundary_particle.mass = 0.05;
    transactional_boundary_fluid.add_particle(valid_boundary_particle);
    transactional_boundary_fluid.add_particle(overflow_boundary_particle);

    piz::RigidBody2D first_transaction_body;
    first_transaction_body.position = {-2.0, 0.0};
    first_transaction_body.mass = 2.0;
    first_transaction_body.moment_of_inertia = 1.0;
    piz::RigidBody2D second_transaction_body;
    second_transaction_body.position = {2.0, 0.0};
    second_transaction_body.mass = 2.0;
    second_transaction_body.moment_of_inertia = 1.0;
    const std::vector<piz::CollisionBody2D> transaction_shapes{
        {1, {{-2.5, -0.5}, {-1.5, 0.5}}, &first_transaction_body,
         {0.5, 0.5}, 0.0},
        {2, {{1.5, -0.5}, {2.5, 0.5}}, &second_transaction_body,
         {0.5, 0.5}, 0.0}
    };
    const auto first_body_position_before = first_transaction_body.position;
    const auto first_body_velocity_before = first_transaction_body.velocity;
    const double first_body_spin_before = first_transaction_body.angular_velocity;
    const auto first_particle_position_before =
        transactional_boundary_fluid.particles()[0].position;
    const auto first_particle_velocity_before =
        transactional_boundary_fluid.particles()[0].velocity;
    const auto second_particle_position_before =
        transactional_boundary_fluid.particles()[1].position;
    const auto second_particle_velocity_before =
        transactional_boundary_fluid.particles()[1].velocity;

    if (transactional_boundary_fluid.resolve_rigid_boundaries(
            transaction_shapes, 1.0, 0.0) ||
        !transactional_boundary_fluid.boundary_contacts().empty() ||
        (first_transaction_body.position - first_body_position_before).length() != 0.0 ||
        (first_transaction_body.velocity - first_body_velocity_before).length() != 0.0 ||
        first_transaction_body.angular_velocity != first_body_spin_before ||
        (transactional_boundary_fluid.particles()[0].position -
         first_particle_position_before).length() != 0.0 ||
        (transactional_boundary_fluid.particles()[0].velocity -
         first_particle_velocity_before).length() != 0.0 ||
        (transactional_boundary_fluid.particles()[1].position -
         second_particle_position_before).length() != 0.0 ||
        (transactional_boundary_fluid.particles()[1].velocity -
         second_particle_velocity_before).length() != 0.0)
        throw std::runtime_error(
            "Failed multi-contact SPH boundary response must roll back every body and fluid particle");

    bool invalid_settings_rejected = false;
    try {
        auto invalid = pressure_settings;
        invalid.smoothing_length = -1.0;
        piz::SphFluid2D invalid_fluid(invalid);
    } catch (const std::invalid_argument&) {
        invalid_settings_rejected = true;
    }
    if (!invalid_settings_rejected)
        throw std::runtime_error("SPH solver must reject invalid smoothing length");

    bool invalid_boundary_radius_rejected = false;
    try {
        auto invalid = pressure_settings;
        invalid.boundary_particle_radius = 0.0;
        piz::SphFluid2D invalid_fluid(invalid);
    } catch (const std::invalid_argument&) {
        invalid_boundary_radius_rejected = true;
    }
    if (!invalid_boundary_radius_rejected)
        throw std::runtime_error("SPH solver must reject non-positive boundary radius");

    auto reduced_boundary_settings = boundary_settings;
    reduced_boundary_settings.boundary_particle_radius = 0.02;
    piz::SphFluid2D reduced_boundary_fluid(reduced_boundary_settings);
    piz::SphFluidParticle2D reduced_boundary_particle;
    reduced_boundary_particle.position = {0.0, 0.55};
    reduced_boundary_particle.velocity = {0.0, -1.0};
    reduced_boundary_fluid.add_particle(reduced_boundary_particle);
    if (!reduced_boundary_fluid.step(0.001) ||
        !reduced_boundary_fluid.resolve_rigid_boundaries(
            boundary_shapes, 0.0, 0.0) ||
        !reduced_boundary_fluid.boundary_contacts().empty())
        throw std::runtime_error(
            "SPH boundary collision radius setting must control circle/OBB contact size");

    // SPH can be reconfigured through the Simulation-owned fluid instance.
    // Valid changes rebuild the smoothing-length broadphase and invalidate
    // stale derived density/pressure values while preserving physical state.
    piz::SphFluid2D configurable_fluid(pressure_settings);
    piz::SphFluidParticle2D configurable_particle;
    configurable_particle.position = {2.0, 3.0};
    configurable_particle.velocity = {0.5, -0.25};
    configurable_fluid.add_particle(configurable_particle);
    auto reconfigured_settings = pressure_settings;
    reconfigured_settings.smoothing_length = 0.75;
    reconfigured_settings.boundary_particle_radius = 0.2;
    reconfigured_settings.viscosity = 0.4;
    if (!configurable_fluid.set_settings(reconfigured_settings) ||
        configurable_fluid.settings().smoothing_length != 0.75 ||
        configurable_fluid.settings().boundary_particle_radius != 0.2 ||
        configurable_fluid.settings().viscosity != 0.4 ||
        configurable_fluid.particles().size() != 1 ||
        configurable_fluid.particles()[0].position.x != 2.0 ||
        configurable_fluid.particles()[0].velocity.y != -0.25 ||
        configurable_fluid.particles()[0].density != 0.0 ||
        configurable_fluid.particles()[0].pressure != 0.0)
        throw std::runtime_error(
            "SPH valid reconfiguration must preserve physical state and refresh derived values");

    auto rejected_reconfiguration = reconfigured_settings;
    rejected_reconfiguration.boundary_particle_radius = 0.0;
    if (configurable_fluid.set_settings(rejected_reconfiguration) ||
        configurable_fluid.settings().boundary_particle_radius != 0.2 ||
        configurable_fluid.particles().size() != 1)
        throw std::runtime_error(
            "Invalid SPH reconfiguration must leave the active settings and particles unchanged");

    bool invalid_particle_rejected = false;
    try {
        piz::SphFluid2D invalid_fluid;
        piz::SphFluidParticle2D invalid_particle;
        invalid_particle.mass = 0.0;
        invalid_fluid.add_particle(invalid_particle);
    } catch (const std::invalid_argument&) {
        invalid_particle_rejected = true;
    }
    if (!invalid_particle_rejected)
        throw std::runtime_error("SPH solver must reject non-positive particle mass");
}
