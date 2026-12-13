#include "engine/simulation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

void test_simulation() {
    piz::Simulation simulation;
    piz::Particle particle;
    particle.position = {0.0, 10.0};
    simulation.add_particle(particle);
    simulation.advance(1.0 / 60.0);

    const auto& result = simulation.particles().front();
    if (!(result.position.y < 10.0)) throw std::runtime_error("Gravity should move particle downward");
    if (std::abs(simulation.simulated_time() - 1.0 / 60.0) > 1e-10)
        throw std::runtime_error("Fixed-step clock should execute two 1/120s steps");
    if (simulation.total_steps() != 2) throw std::runtime_error("Step counter should track executed steps");

    const auto before = result.position.y;
    simulation.advance(0.0);
    simulation.advance(std::numeric_limits<double>::quiet_NaN());
    simulation.advance(std::numeric_limits<double>::infinity());
    if (simulation.particles().front().position.y != before)
        throw std::runtime_error("Invalid frame deltas must not advance simulation");

    // Integrated particle-particle contacts share the fixed-step world clock.
    piz::SimulationSettings particle_settings;
    particle_settings.gravity = {0.0, 0.0};
    particle_settings.restitution = 1.0;
    piz::Simulation particle_world(particle_settings);
    piz::Particle particle_left;
    particle_left.position = {-0.4, 0.0};
    particle_left.velocity = {1.0, 0.0};
    particle_left.radius = 0.5;
    piz::Particle particle_right;
    particle_right.position = {0.4, 0.0};
    particle_right.velocity = {-1.0, 0.0};
    particle_right.radius = 0.5;
    particle_world.add_particle(particle_left);
    particle_world.add_particle(particle_right);
    particle_world.step();
    if (!particle_world.last_particle_collision_step_succeeded() ||
        !particle_world.last_collision_step_succeeded() ||
        particle_world.particle_collision_contacts().size() != 1 ||
        std::abs(particle_world.particles()[0].velocity.x + 1.0) > 1e-8 ||
        std::abs(particle_world.particles()[1].velocity.x - 1.0) > 1e-8)
        throw std::runtime_error(
            "Fixed-step Simulation must resolve and expose particle-particle contacts");

    // Integrated particle-to-rigid floor contact uses the world restitution setting.
    piz::SimulationSettings particle_rigid_settings;
    particle_rigid_settings.gravity = {0.0, 0.0};
    particle_rigid_settings.restitution = 1.0;
    piz::Simulation particle_rigid_world(particle_rigid_settings);
    piz::Particle falling_particle;
    falling_particle.position = {0.0, 0.8};
    falling_particle.velocity = {0.0, -1.0};
    falling_particle.radius = 0.5;
    particle_rigid_world.add_particle(falling_particle);
    piz::RigidBody2D particle_floor;
    particle_floor.position = {0.0, 0.0};
    particle_floor.is_static = true;
    particle_rigid_world.add_rigid_body(particle_floor, {5.0, 0.5});
    particle_rigid_world.step();
    if (!particle_rigid_world.last_collision_step_succeeded() ||
        particle_rigid_world.particle_rigid_collision_contacts().size() != 1 ||
        particle_rigid_world.particles()[0].velocity.y <= 0.0)
        throw std::runtime_error(
            "Simulation must integrate particle-to-rigid contacts in its fixed step");

    // The SPH solver participates in the same fixed-step clock and world reset.
    piz::Simulation fluid_world;
    piz::SphFluidParticle2D fluid_sample;
    fluid_sample.position = {0.0, 3.0};
    fluid_sample.mass = 0.05;
    fluid_world.sph_fluid().add_particle(fluid_sample);
    fluid_world.step();
    const double fluid_step_seconds = fluid_world.settings().fixed_time_step;
    const double expected_fluid_y =
        3.0 - 9.80665 * fluid_step_seconds * fluid_step_seconds;
    if (!fluid_world.last_fluid_step_succeeded() ||
        fluid_world.sph_fluid().particles().size() != 1 ||
        std::abs(fluid_world.sph_fluid().particles().front().position.y -
                 expected_fluid_y) > 1e-10)
        throw std::runtime_error(
            "Simulation must advance SPH particles exactly once per fixed step");
    fluid_world.clear();
    if (!fluid_world.sph_fluid().particles().empty() ||
        !fluid_world.last_fluid_step_succeeded())
        throw std::runtime_error("Simulation clear must reset the SPH subsystem");

    // The fixed-step world also resolves SPH particles against its static OBB floor.
    piz::Simulation fluid_boundary_world;
    piz::RigidBody2D fluid_floor;
    fluid_floor.is_static = true;
    fluid_boundary_world.add_rigid_body(fluid_floor, {5.0, 0.5});
    piz::SphFluidParticle2D falling_fluid_particle;
    falling_fluid_particle.position = {0.0, 0.55};
    falling_fluid_particle.velocity = {0.0, -1.0};
    fluid_boundary_world.sph_fluid().add_particle(falling_fluid_particle);
    fluid_boundary_world.step();
    if (!fluid_boundary_world.last_fluid_step_succeeded() ||
        fluid_boundary_world.sph_fluid().boundary_contacts().size() != 1 ||
        !(fluid_boundary_world.sph_fluid().particles()[0].position.y > 0.55))
        throw std::runtime_error(
            "Simulation must resolve SPH particles against rigid-body boundaries");

    // Wave fields can be configured and advanced by the main fixed-step clock.
    piz::Simulation wave_world;
    piz::WaveFieldSettings2D wave_settings;
    wave_settings.width = 21;
    wave_settings.height = 21;
    wave_settings.cell_spacing = 0.2;
    wave_settings.wave_speed = 1.0;
    wave_settings.damping = 0.1;
    if (!wave_world.wave_field().configure(wave_settings) ||
        !wave_world.wave_field().add_impulse(10, 10, 1.0))
        throw std::runtime_error("Simulation wave field fixture must configure and accept a pulse");
    wave_world.step();
    if (!wave_world.last_wave_step_succeeded() ||
        !(wave_world.wave_field().displacement_at(9, 10) > 0.0) ||
        !(wave_world.wave_field().displacement_at(10, 10) < 1.0))
        throw std::runtime_error(
            "Simulation fixed step must advance and propagate the wave field");
    wave_world.clear();
    if (!wave_world.last_wave_step_succeeded() ||
        wave_world.wave_field().has_activity() ||
        wave_world.wave_field().displacement_at(10, 10) != 0.0)
        throw std::runtime_error("Simulation clear must reset wave state while preserving configuration");

    piz::Simulation bounded;
    bounded.advance(1.0);
    if (bounded.total_steps() != bounded.settings().max_substeps)
        throw std::runtime_error("Frame advance must respect the substep budget");
    if (!(bounded.dropped_time_seconds() > 0.0))
        throw std::runtime_error("Excess frame time must be accounted as dropped time");
    if (!(bounded.interpolation_alpha() >= 0.0 && bounded.interpolation_alpha() < 1.0))
        throw std::runtime_error("Interpolation alpha must remain in [0, 1)");

    bool rejected = false;
    try {
        auto invalid = bounded.settings();
        invalid.fixed_time_step = std::numeric_limits<double>::quiet_NaN();
        piz::Simulation invalid_simulation(invalid);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    if (!rejected) throw std::runtime_error("Non-finite fixed timestep must be rejected");

    bool invalid_restitution_rejected = false;
    try {
        auto invalid = bounded.settings();
        invalid.restitution = 1.1;
        piz::Simulation invalid_simulation(invalid);
    } catch (const std::invalid_argument&) {
        invalid_restitution_rejected = true;
    }
    if (!invalid_restitution_rejected)
        throw std::runtime_error("Out-of-range restitution must be rejected");

    bool invalid_friction_rejected = false;
    try {
        auto invalid = bounded.settings();
        invalid.friction = -0.1;
        piz::Simulation invalid_simulation(invalid);
    } catch (const std::invalid_argument&) {
        invalid_friction_rejected = true;
    }
    if (!invalid_friction_rejected)
        throw std::runtime_error("Negative friction must be rejected");

    // Simulation settings must control both CCD impact friction and spin.
    piz::SimulationSettings friction_settings{0.5, {0.0, 0.0}, 1};
    friction_settings.friction = 0.5;
    piz::Simulation friction_world(friction_settings);
    piz::RigidBody2D friction_floor;
    friction_floor.position = {0.0, 0.0};
    friction_floor.is_static = true;
    friction_world.add_rigid_body(friction_floor, {5.0, 0.5});
    piz::RigidBody2D friction_box;
    friction_box.position = {0.0, 2.0};
    friction_box.velocity = {4.0, -4.0};
    friction_world.add_rigid_body(friction_box, {0.5, 0.5});
    friction_world.step();
    const auto& friction_result = friction_world.rigid_bodies()[1];
    if (!friction_world.last_collision_step_succeeded() ||
        !(friction_result.velocity.x < 4.0) ||
        std::abs(friction_result.angular_velocity) < 1e-6)
        throw std::runtime_error(
            "Simulation friction setting must affect CCD tangential velocity and spin");

    piz::Simulation world;
    piz::RigidBody2D floor;
    floor.position = {0.0, 0.0};
    floor.is_static = true;
    world.add_rigid_body(floor, {2.0, 0.5});
    piz::RigidBody2D box;
    box.position = {0.0, 0.8};
    auto& simulated_box = world.add_rigid_body(box, {0.5, 0.5});
    world.step();
    if (!world.last_collision_step_succeeded())
        throw std::runtime_error("Simulation must execute its rigid-body collision pipeline");
    if (world.collision_contacts().empty())
        throw std::runtime_error("Simulation must expose detected rigid-body contacts");
    if (!(simulated_box.position.y > 0.8))
        throw std::runtime_error("Integrated collision response must correct penetration");
    if (world.rigid_bodies().front().position.y != 0.0)
        throw std::runtime_error("Static rigid bodies must remain fixed");

    // A symmetric box settling on a flat floor should not gain spurious spin.
    piz::Simulation resting_world;
    piz::RigidBody2D resting_floor;
    resting_floor.position = {0.0, 0.0};
    resting_floor.is_static = true;
    resting_world.add_rigid_body(resting_floor, {5.0, 0.5});
    piz::RigidBody2D falling_box;
    falling_box.position = {0.0, 1.2};
    auto& settled_box = resting_world.add_rigid_body(falling_box, {0.5, 0.5});
    for (int step = 0; step < 600; ++step) {
        resting_world.step();
        if (!resting_world.last_collision_step_succeeded())
            throw std::runtime_error("Resting contact simulation must remain valid");
    }
    if (!settled_box.position.is_finite() || !settled_box.velocity.is_finite() ||
        !std::isfinite(settled_box.angle_radians) ||
        !std::isfinite(settled_box.angular_velocity))
        throw std::runtime_error("Resting contact state must remain finite");
    if (std::abs(settled_box.angular_velocity) > 0.05 ||
        std::abs(settled_box.angle_radians) > 0.05)
        throw std::runtime_error("Symmetric two-point resting contact must not introduce artificial spin");
    if (std::abs(settled_box.velocity.y) > 0.1 ||
        settled_box.position.y < 0.9 || settled_box.position.y > 1.2)
        throw std::runtime_error("Resting box must settle near the floor without persistent vertical jitter");

    // Stress a small vertical stack to catch long-run penetration and state blow-up.
    // Store indices rather than pointers: adding bodies may reallocate the backing vector.
    piz::Simulation stack_world;
    piz::RigidBody2D stack_floor;
    stack_floor.position = {0.0, 0.0};
    stack_floor.is_static = true;
    stack_world.add_rigid_body(stack_floor, {5.0, 0.5});
    for (int i = 0; i < 3; ++i) {
        piz::RigidBody2D stack_box;
        stack_box.position = {0.0, 1.0 + static_cast<double>(i)};
        stack_world.add_rigid_body(stack_box, {0.5, 0.5});
    }
    for (int step = 0; step < 900; ++step) {
        stack_world.step();
        if (!stack_world.last_collision_step_succeeded())
            throw std::runtime_error("Stacked rigid-body simulation must remain valid");
    }
    const auto& stacked_bodies = stack_world.rigid_bodies();
    for (std::size_t i = 1; i < stacked_bodies.size(); ++i) {
        const auto& body = stacked_bodies[i];
        if (!body.position.is_finite() || !body.velocity.is_finite() ||
            !std::isfinite(body.angle_radians) || !std::isfinite(body.angular_velocity))
            throw std::runtime_error("Stacked rigid-body state must remain finite");
        if (body.position.y < 0.8 || body.position.y > 5.0)
            throw std::runtime_error("Stacked rigid bodies must remain within stable vertical bounds");
        if (i > 1 && body.position.y < stacked_bodies[i - 1].position.y + 0.75)
            throw std::runtime_error("Stacked rigid bodies must not collapse through one another");
    }


    // End-to-end high-speed body must not tunnel through a static wall.
    piz::Simulation fast_world({1.0, {0.0, 0.0}, 1});
    piz::RigidBody2D fast_wall;
    fast_wall.position = {0.0, 0.0};
    fast_wall.is_static = true;
    fast_world.add_rigid_body(fast_wall, {0.5, 1.0});
    piz::RigidBody2D fast_box;
    fast_box.position = {-5.0, 0.0};
    fast_box.velocity = {10.0, 0.0};
    fast_world.add_rigid_body(fast_box, {0.25, 0.25});
    fast_world.step();
    if (!fast_world.last_collision_step_succeeded() ||
        fast_world.rigid_bodies()[1].position.x > -0.749 ||
        fast_world.rigid_bodies()[1].position.x < -0.751 ||
        std::abs(fast_world.rigid_bodies()[1].velocity.x) > 1e-12)
        throw std::runtime_error(
            "Simulation CCD must prevent a fast body tunneling through a static wall; x=" +
            std::to_string(fast_world.rigid_bodies()[1].position.x) +
            ", vx=" + std::to_string(fast_world.rigid_bodies()[1].velocity.x) +
            ", pipeline=" + (fast_world.last_collision_step_succeeded() ? "true" : "false"));


    // End-to-end dynamic-vs-dynamic CCD: high-speed bodies must exchange
    // velocity at impact rather than pass through one another.
    piz::SimulationSettings elastic_settings{1.0, {0.0, 0.0}, 1};
    elastic_settings.restitution = 1.0;
    piz::Simulation dynamic_fast_world(elastic_settings);
    piz::RigidBody2D dynamic_left;
    dynamic_left.position = {-5.0, 0.0};
    dynamic_left.velocity = {10.0, 0.0};
    piz::RigidBody2D dynamic_right;
    dynamic_right.position = {5.0, 0.0};
    dynamic_right.velocity = {-10.0, 0.0};
    dynamic_fast_world.add_rigid_body(dynamic_left, {0.25, 0.25});
    dynamic_fast_world.add_rigid_body(dynamic_right, {0.25, 0.25});
    dynamic_fast_world.step();
    const auto& dynamic_results = dynamic_fast_world.rigid_bodies();
    if (!dynamic_fast_world.last_collision_step_succeeded() ||
        std::abs(dynamic_results[0].velocity.x + 10.0) > 1e-8 ||
        std::abs(dynamic_results[1].velocity.x - 10.0) > 1e-8 ||
        dynamic_results[0].position.x >= dynamic_results[1].position.x)
        throw std::runtime_error(
            "Simulation dynamic CCD must prevent fast body tunneling; x0=" +
            std::to_string(dynamic_results[0].position.x) +
            ", x1=" + std::to_string(dynamic_results[1].position.x) +
            ", vx0=" + std::to_string(dynamic_results[0].velocity.x) +
            ", vx1=" + std::to_string(dynamic_results[1].velocity.x));

    // Reversing insertion/ID order must not change the physical result.
    piz::Simulation reversed_dynamic_world(elastic_settings);
    reversed_dynamic_world.add_rigid_body(dynamic_right, {0.25, 0.25});
    reversed_dynamic_world.add_rigid_body(dynamic_left, {0.25, 0.25});
    reversed_dynamic_world.step();
    const auto& reversed_results = reversed_dynamic_world.rigid_bodies();
    if (!reversed_dynamic_world.last_collision_step_succeeded() ||
        std::abs(reversed_results[0].velocity.x - 10.0) > 1e-8 ||
        std::abs(reversed_results[1].velocity.x + 10.0) > 1e-8 ||
        reversed_results[0].position.x <= reversed_results[1].position.x)
        throw std::runtime_error(
            "Dynamic CCD must be independent of body insertion order; vx0=" +
            std::to_string(reversed_results[0].velocity.x) +
            ", vx1=" + std::to_string(reversed_results[1].velocity.x));

    // Unequal-mass elastic impact checks impulse distribution and momentum.
    piz::Simulation unequal_mass_world(elastic_settings);
    piz::RigidBody2D light_body;
    light_body.position = {-5.0, 0.0};
    light_body.velocity = {10.0, 0.0};
    light_body.mass = 1.0;
    piz::RigidBody2D heavy_body;
    heavy_body.position = {5.0, 0.0};
    heavy_body.velocity = {-10.0, 0.0};
    heavy_body.mass = 3.0;
    unequal_mass_world.add_rigid_body(light_body, {0.25, 0.25});
    unequal_mass_world.add_rigid_body(heavy_body, {0.25, 0.25});
    unequal_mass_world.step();
    const auto& unequal_results = unequal_mass_world.rigid_bodies();
    const double initial_momentum = 1.0 * 10.0 + 3.0 * -10.0;
    const double final_momentum =
        unequal_results[0].mass * unequal_results[0].velocity.x +
        unequal_results[1].mass * unequal_results[1].velocity.x;
    if (!unequal_mass_world.last_collision_step_succeeded() ||
        std::abs(unequal_results[0].velocity.x + 20.0) > 1e-7 ||
        std::abs(unequal_results[1].velocity.x) > 1e-7 ||
        std::abs(final_momentum - initial_momentum) > 1e-7)
        throw std::runtime_error(
            "Unequal-mass elastic CCD must distribute impulse and conserve momentum; "
            "vx0=" + std::to_string(unequal_results[0].velocity.x) +
            ", vx1=" + std::to_string(unequal_results[1].velocity.x) +
            ", p=" + std::to_string(final_momentum));

    // Inelastic dynamic impact verifies restitution is applied consistently by CCD.
    piz::SimulationSettings inelastic_settings{1.0, {0.0, 0.0}, 1};
    inelastic_settings.restitution = 0.5;
    piz::Simulation inelastic_world(inelastic_settings);
    piz::RigidBody2D inelastic_left;
    inelastic_left.position = {-5.0, 0.0};
    inelastic_left.velocity = {10.0, 0.0};
    piz::RigidBody2D inelastic_right;
    inelastic_right.position = {5.0, 0.0};
    inelastic_right.velocity = {-10.0, 0.0};
    inelastic_world.add_rigid_body(inelastic_left, {0.25, 0.25});
    inelastic_world.add_rigid_body(inelastic_right, {0.25, 0.25});
    inelastic_world.step();
    const auto& inelastic_results = inelastic_world.rigid_bodies();
    if (!inelastic_world.last_collision_step_succeeded() ||
        std::abs(inelastic_results[0].velocity.x + 5.0) > 1e-7 ||
        std::abs(inelastic_results[1].velocity.x - 5.0) > 1e-7)
        throw std::runtime_error(
            "Inelastic dynamic CCD must honor restitution=0.5; vx0=" +
            std::to_string(inelastic_results[0].velocity.x) +
            ", vx1=" + std::to_string(inelastic_results[1].velocity.x));


    // Three-body chain impact: the first impact must be rescheduled so the
    // transferred velocity can trigger a second impact in the same fixed step.
    piz::SimulationSettings chain_settings{1.0, {0.0, 0.0}, 1};
    chain_settings.restitution = 1.0;
    piz::Simulation chain_world(chain_settings);
    piz::RigidBody2D chain_left;
    chain_left.position = {-5.0, 0.0};
    chain_left.velocity = {10.0, 0.0};
    piz::RigidBody2D chain_middle;
    chain_middle.position = {0.0, 0.0};
    piz::RigidBody2D chain_right;
    chain_right.position = {5.0, 0.0};
    chain_world.add_rigid_body(chain_left, {0.25, 0.25});
    chain_world.add_rigid_body(chain_middle, {0.25, 0.25});
    chain_world.add_rigid_body(chain_right, {0.25, 0.25});
    chain_world.step();
    const auto& chain_results = chain_world.rigid_bodies();
    if (!chain_world.last_collision_step_succeeded() ||
        std::abs(chain_results[0].velocity.x) > 1e-7 ||
        std::abs(chain_results[1].velocity.x) > 1e-7 ||
        std::abs(chain_results[2].velocity.x - 10.0) > 1e-7 ||
        chain_results[0].position.x >= chain_results[1].position.x ||
        chain_results[1].position.x >= chain_results[2].position.x)
        throw std::runtime_error(
            "Time-ordered CCD must propagate a chain impact within one fixed step; " +
            std::to_string(chain_results[0].velocity.x) + ", " +
            std::to_string(chain_results[1].velocity.x) + ", " +
            std::to_string(chain_results[2].velocity.x));


    // Reversing insertion order must preserve the same spatial chain result.
    piz::Simulation reversed_chain_world(chain_settings);
    reversed_chain_world.add_rigid_body(chain_right, {0.25, 0.25});
    reversed_chain_world.add_rigid_body(chain_middle, {0.25, 0.25});
    reversed_chain_world.add_rigid_body(chain_left, {0.25, 0.25});
    reversed_chain_world.step();
    const auto& reversed_chain = reversed_chain_world.rigid_bodies();
    const double chain_momentum =
        chain_results[0].mass * chain_results[0].velocity.x +
        chain_results[1].mass * chain_results[1].velocity.x +
        chain_results[2].mass * chain_results[2].velocity.x;
    const double reversed_chain_momentum =
        reversed_chain[0].mass * reversed_chain[0].velocity.x +
        reversed_chain[1].mass * reversed_chain[1].velocity.x +
        reversed_chain[2].mass * reversed_chain[2].velocity.x;
    if (!reversed_chain_world.last_collision_step_succeeded() ||
        std::abs(reversed_chain[0].velocity.x - 10.0) > 1e-7 ||
        std::abs(reversed_chain[1].velocity.x) > 1e-7 ||
        std::abs(reversed_chain[2].velocity.x) > 1e-7 ||
        std::abs(reversed_chain[0].position.x - chain_results[2].position.x) > 1e-7 ||
        std::abs(reversed_chain[1].position.x - chain_results[1].position.x) > 1e-7 ||
        std::abs(reversed_chain[2].position.x - chain_results[0].position.x) > 1e-7 ||
        std::abs(chain_momentum - 10.0) > 1e-7 ||
        std::abs(reversed_chain_momentum - chain_momentum) > 1e-7)
        throw std::runtime_error(
            "Time-ordered chain CCD must preserve momentum and insertion-order independence");


    // An off-centre CCD impact must transfer angular momentum as well as
    // linear momentum. The contact point is reconstructed from the impact AABBs.
    piz::Simulation offset_impact_world(elastic_settings);
    piz::RigidBody2D offset_left;
    offset_left.position = {-5.0, 0.0};
    offset_left.velocity = {10.0, 0.0};
    piz::RigidBody2D offset_right;
    offset_right.position = {0.0, 0.3};
    offset_impact_world.add_rigid_body(offset_left, {0.25, 0.25});
    offset_impact_world.add_rigid_body(offset_right, {0.25, 0.25});
    offset_impact_world.step();
    const auto& offset_results = offset_impact_world.rigid_bodies();
    if (!offset_impact_world.last_collision_step_succeeded() ||
        std::abs(offset_results[0].angular_velocity) < 1e-6 ||
        std::abs(offset_results[1].angular_velocity) < 1e-6 ||
        std::abs(offset_results[0].angular_velocity -
                 offset_results[1].angular_velocity) > 1e-7)
        throw std::runtime_error(
            "Off-centre CCD impact must produce equal-and-opposite angular response");

    // A failed CCD step must not leave the previous frame's contacts visible.
    piz::Simulation failed_step_world;
    piz::RigidBody2D failed_floor;
    failed_floor.is_static = true;
    failed_step_world.add_rigid_body(failed_floor, {2.0, 0.5});
    piz::RigidBody2D failed_box;
    failed_box.position = {0.0, 0.8};
    failed_step_world.add_rigid_body(failed_box, {0.5, 0.5});
    failed_step_world.step();
    if (!failed_step_world.last_collision_step_succeeded() ||
        failed_step_world.collision_contacts().empty())
        throw std::runtime_error("Failure regression fixture must first produce a contact");
    failed_step_world.rigid_bodies()[1].velocity.x =
        std::numeric_limits<double>::quiet_NaN();
    failed_step_world.step();
    if (failed_step_world.last_collision_step_succeeded() ||
        !failed_step_world.collision_contacts().empty())
        throw std::runtime_error(
            "Failed collision steps must clear stale contacts from the previous frame");

    bool invalid_body_rejected = false;
    try {
        world.add_rigid_body({}, {0.0, 1.0});
    } catch (const std::invalid_argument&) {
        invalid_body_rejected = true;
    }
    if (!invalid_body_rejected)
        throw std::runtime_error("Non-positive rigid-body half extents must be rejected");

    world.clear();
    if (!world.rigid_bodies().empty() || !world.collision_contacts().empty() ||
        !world.last_collision_step_succeeded())
        throw std::runtime_error("Clear must reset rigid bodies and collision state");

    simulation.clear();
    if (simulation.total_steps() != 0 || simulation.dropped_time_seconds() != 0.0 ||
        simulation.simulated_time() != 0.0 || !simulation.particles().empty())
        throw std::runtime_error("Clear must reset simulation state and statistics");
}
