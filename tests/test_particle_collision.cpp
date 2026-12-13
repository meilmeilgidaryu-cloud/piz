#include "engine/particle_collision.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

void test_particle_collision() {
    piz::ParticleCollisionPipeline2D pipeline(1.0);
    std::vector<piz::Particle> particles(2);
    particles[0].position = {-0.4, 0.0};
    particles[0].velocity = {1.0, 0.0};
    particles[0].radius = 0.5;
    particles[1].position = {0.4, 0.0};
    particles[1].velocity = {-1.0, 0.0};
    particles[1].radius = 0.5;

    std::vector<piz::ParticleContact2D> contacts;
    if (!pipeline.solve(particles, contacts, 1.0, 0.0) || contacts.size() != 1)
        throw std::runtime_error("Overlapping particles must generate one contact");
    if (std::abs(particles[0].velocity.x + 1.0) > 1e-9 ||
        std::abs(particles[1].velocity.x - 1.0) > 1e-9)
        throw std::runtime_error("Equal-mass elastic particle impact must exchange velocities");
    if (std::abs(particles[0].velocity.x + particles[1].velocity.x) > 1e-9 ||
        !(particles[0].position.x < -0.4 && particles[1].position.x > 0.4))
        throw std::runtime_error("Particle collision must conserve momentum and correct overlap");
    if (contacts.front().particle_a != 1 || contacts.front().particle_b != 2 ||
        !contacts.front().point.is_finite() || !contacts.front().normal.is_finite())
        throw std::runtime_error("Particle contact telemetry must be finite and deterministically ordered");

    // A static particle must absorb the normal impulse without changing state.
    piz::Particle fixed;
    fixed.position = {0.0, 0.0};
    fixed.radius = 0.5;
    fixed.is_static = true;
    piz::Particle moving;
    moving.position = {0.8, 0.0};
    moving.velocity = {-1.0, 0.0};
    moving.radius = 0.5;
    std::vector<piz::Particle> static_pair{fixed, moving};
    if (!pipeline.solve(static_pair, contacts, 0.0, 0.0) ||
        contacts.size() != 1 ||
        std::abs(static_pair[0].position.x) > 1e-12 ||
        std::abs(static_pair[0].velocity.x) > 1e-12 ||
        std::abs(static_pair[1].velocity.x) > 1e-9)
        throw std::runtime_error("Static particle collision must preserve the fixed particle");

    // Tangential Coulomb friction is bounded by the normal impulse.
    moving.velocity = {-1.0, 2.0};
    std::vector<piz::Particle> friction_pair{fixed, moving};
    if (!pipeline.solve(friction_pair, contacts, 0.0, 1.0) ||
        friction_pair[1].velocity.y >= 2.0)
        throw std::runtime_error("Particle collision friction must reduce tangential speed");

    // A no-contact frame is cached, but changing collision-relevant state
    // must invalidate the cache and detect the newly dynamic overlapping pair.
    piz::Particle fixed_a;
    piz::Particle fixed_b;
    fixed_a.is_static = true;
    fixed_b.is_static = true;
    std::vector<piz::Particle> unchanged_pair{fixed_a, fixed_b};
    if (!pipeline.solve(unchanged_pair, contacts) || !contacts.empty())
        throw std::runtime_error("Overlapping static particles must not generate solver contacts");
    unchanged_pair[1].is_static = false;
    if (!pipeline.solve(unchanged_pair, contacts) || contacts.size() != 1)
        throw std::runtime_error("Changing static state must invalidate a no-contact cache");

    // Reusing the pipeline with no possible pairs must clear old contacts.
    std::vector<piz::Particle> isolated(1);
    isolated.front().position = {100.0, 100.0};
    if (!pipeline.solve(isolated, contacts) || !contacts.empty())
        throw std::runtime_error("Particle collision pipeline must clear stale contacts");

    // Contact detection must complete before any positional correction.
    std::vector<piz::Particle> contact_triangle(3);
    contact_triangle[0].position = {0.0, 0.0};
    contact_triangle[1].position = {0.5, 0.0};
    contact_triangle[2].position = {0.25, 0.4};
    for (auto& particle : contact_triangle) particle.radius = 0.6;
    if (!pipeline.solve(contact_triangle, contacts) || contacts.size() != 3)
        throw std::runtime_error(
            "Particle pipeline must retain every overlap from the pre-solve configuration");


    // A particle moving into a static oriented box must bounce without moving it.
    piz::RigidBody2D static_floor;
    static_floor.position = {0.0, 0.0};
    static_floor.is_static = true;
    const std::vector<piz::CollisionBody2D> floor_shape{
        {1, {{-5.0, -0.5}, {5.0, 0.5}}, &static_floor, {5.0, 0.5}, 0.0}};
    piz::Particle falling;
    falling.position = {0.0, 0.8};
    falling.velocity = {0.0, -2.0};
    falling.radius = 0.5;
    std::vector<piz::Particle> floor_particles{falling};
    std::vector<piz::ParticleRigidContact2D> particle_rigid_contacts;
    if (!pipeline.solve_against_rigid_bodies(
            floor_particles, floor_shape, particle_rigid_contacts, 1.0, 0.0) ||
        particle_rigid_contacts.size() != 1 ||
        floor_particles[0].velocity.y < 1.99 ||
        std::abs(static_floor.position.y) > 1e-12 ||
        std::abs(static_floor.velocity.y) > 1e-12)
        throw std::runtime_error(
            "Particle must bounce elastically from a static rigid-body floor");

    // A dynamic body receives the opposite normal impulse and conserves momentum.
    piz::RigidBody2D dynamic_box;
    dynamic_box.position = {0.0, 0.0};
    dynamic_box.mass = 2.0;
    dynamic_box.moment_of_inertia = 1.0;
    std::vector<piz::CollisionBody2D> dynamic_shape{
        {1, {{-0.5, -0.5}, {0.5, 0.5}}, &dynamic_box, {0.5, 0.5}, 0.0}};
    piz::Particle incoming;
    incoming.position = {0.0, 0.8};
    incoming.velocity = {0.0, -1.0};
    incoming.radius = 0.5;
    std::vector<piz::Particle> incoming_particles{incoming};
    const double momentum_before = incoming.mass * incoming.velocity.y +
        dynamic_box.mass * dynamic_box.velocity.y;
    if (!pipeline.solve_against_rigid_bodies(
            incoming_particles, dynamic_shape, particle_rigid_contacts, 0.0, 0.0) ||
        particle_rigid_contacts.size() != 1 ||
        std::abs(incoming_particles[0].velocity.y + 1.0 / 3.0) > 1e-7 ||
        std::abs(dynamic_box.velocity.y + 1.0 / 3.0) > 1e-7 ||
        std::abs(incoming_particles[0].mass * incoming_particles[0].velocity.y +
                 dynamic_box.mass * dynamic_box.velocity.y - momentum_before) > 1e-7)
        throw std::runtime_error(
            "Particle-to-rigid impulse must transfer momentum to a dynamic body");

    // An off-centre impact against a dynamic OBB transfers angular momentum
    // while conserving the linear momentum of the particle/body pair.
    piz::RigidBody2D off_center_body;
    off_center_body.mass = 2.0;
    off_center_body.moment_of_inertia = 1.0;
    const std::vector<piz::CollisionBody2D> off_center_shape{
        {1, {{-0.5, -0.5}, {0.5, 0.5}}, &off_center_body, {0.5, 0.5}, 0.0}};
    piz::Particle off_center_particle;
    off_center_particle.position = {0.3, 0.8};
    off_center_particle.velocity = {0.0, -1.0};
    off_center_particle.radius = 0.5;
    std::vector<piz::Particle> off_center_particles{off_center_particle};
    const double off_center_momentum_before =
        off_center_particle.mass * off_center_particle.velocity.y +
        off_center_body.mass * off_center_body.velocity.y;
    if (!pipeline.solve_against_rigid_bodies(
            off_center_particles, off_center_shape, particle_rigid_contacts, 0.0, 0.0) ||
        particle_rigid_contacts.size() != 1 ||
        std::abs(off_center_body.angular_velocity) < 0.05 ||
        std::abs(off_center_particles[0].mass * off_center_particles[0].velocity.y +
                 off_center_body.mass * off_center_body.velocity.y -
                 off_center_momentum_before) > 1e-7)
        throw std::runtime_error(
            "Off-centre particle-to-OBB impact must transfer spin and conserve momentum");

    // Tangential friction at a static OBB floor must be Coulomb-bounded by
    // the normal impulse and reduce, but not reverse, horizontal particle speed.
    piz::Particle sliding_particle;
    sliding_particle.position = {0.0, 0.8};
    sliding_particle.velocity = {2.0, -2.0};
    sliding_particle.radius = 0.5;
    std::vector<piz::Particle> sliding_particles{sliding_particle};
    if (!pipeline.solve_against_rigid_bodies(
            sliding_particles, floor_shape, particle_rigid_contacts, 0.0, 0.5) ||
        particle_rigid_contacts.size() != 1 ||
        !(sliding_particles[0].velocity.x > 0.0 &&
          sliding_particles[0].velocity.x < sliding_particle.velocity.x))
        throw std::runtime_error(
            "Particle-to-static-OBB friction must reduce tangential velocity without reversal");

    // Tiny positive masses whose reciprocals overflow must be rejected,
    // and a failed call must not retain contacts from a prior successful frame.
    piz::RigidBody2D invalid_mass_body;
    invalid_mass_body.mass = std::numeric_limits<double>::denorm_min();
    const std::vector<piz::CollisionBody2D> invalid_mass_shape{
        {1, {{-0.5, -0.5}, {0.5, 0.5}}, &invalid_mass_body, {0.5, 0.5}, 0.0}};
    std::vector<piz::Particle> invalid_mass_particles{falling};
    if (pipeline.solve_against_rigid_bodies(
            invalid_mass_particles, invalid_mass_shape, particle_rigid_contacts) ||
        !particle_rigid_contacts.empty())
        throw std::runtime_error(
            "Particle-rigid solver must reject non-finite inverse mass and clear contacts");

    // Rotated OBB contact uses its true local geometry rather than the enclosing AABB.
    piz::RigidBody2D rotated_wall;
    rotated_wall.is_static = true;
    rotated_wall.angle_radians = 0.7853981633974483;
    const piz::Vector2 rotated_center =
        piz::Vector2{-0.7071067811865475, 0.7071067811865475};
    piz::Particle rotated_incoming;
    rotated_incoming.position = rotated_center;
    rotated_incoming.velocity = {1.414213562373095, -1.414213562373095};
    rotated_incoming.radius = 0.6;
    std::vector<piz::Particle> rotated_particles{rotated_incoming};
    const std::vector<piz::CollisionBody2D> rotated_wall_shape{
        {1, {{-1.0, -1.0}, {1.0, 1.0}}, &rotated_wall, {0.5, 0.5}, rotated_wall.angle_radians}};
    if (!pipeline.solve_against_rigid_bodies(
            rotated_particles, rotated_wall_shape, particle_rigid_contacts, 1.0, 0.0) ||
        particle_rigid_contacts.size() != 1 ||
        (rotated_particles[0].velocity - rotated_incoming.velocity).length() < 1.0)
        throw std::runtime_error(
            "Particle collision must resolve against the actual rotated OBB surface");

    // A circle centered inside an OBB is expelled through its nearest face
    // using a deterministic fallback normal and finite positional correction.
    piz::RigidBody2D containing_box;
    containing_box.is_static = true;
    const std::vector<piz::CollisionBody2D> containing_shape{
        {1, {{-1.0, -1.0}, {1.0, 1.0}}, &containing_box, {1.0, 1.0}, 0.0}};
    piz::Particle enclosed_particle;
    enclosed_particle.position = {0.0, 0.0};
    enclosed_particle.radius = 0.25;
    std::vector<piz::Particle> enclosed_particles{enclosed_particle};
    if (!pipeline.solve_against_rigid_bodies(
            enclosed_particles, containing_shape, particle_rigid_contacts) ||
        particle_rigid_contacts.size() != 1 ||
        particle_rigid_contacts.front().normal.x >= -0.99 ||
        !(enclosed_particles[0].position.x > 0.8) ||
        !enclosed_particles[0].position.is_finite())
        throw std::runtime_error(
            "A particle inside an OBB must be deterministically expelled through the nearest face");

    // Rigid-rigid broadphase pairs are not particle-rigid contacts and must
    // be ignored, including when the particle array is empty.
    piz::RigidBody2D overlap_a;
    piz::RigidBody2D overlap_b;
    overlap_a.is_static = true;
    overlap_b.is_static = true;
    overlap_a.position = {0.0, 0.0};
    overlap_b.position = {0.2, 0.0};
    const std::vector<piz::CollisionBody2D> overlapping_rigid_shapes{
        {1, {{-0.5, -0.5}, {0.5, 0.5}}, &overlap_a, {0.5, 0.5}, 0.0},
        {2, {{-0.3, -0.5}, {0.7, 0.5}}, &overlap_b, {0.5, 0.5}, 0.0}
    };
    std::vector<piz::Particle> no_particles;
    if (!pipeline.solve_against_rigid_bodies(
            no_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        !particle_rigid_contacts.empty())
        throw std::runtime_error(
            "Particle-rigid pipeline must ignore rigid-rigid broadphase pairs");

    piz::Particle far_particle;
    far_particle.position = {100.0, 100.0};
    std::vector<piz::Particle> far_particles{far_particle};
    if (!pipeline.solve_against_rigid_bodies(
            far_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        !particle_rigid_contacts.empty())
        throw std::runtime_error(
            "Rigid-rigid broadphase candidates must be ignored when particles exist");
    // A second identical contact-free call must be safely reusable.
    if (!pipeline.solve_against_rigid_bodies(
            far_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        !particle_rigid_contacts.empty())
        throw std::runtime_error("Unchanged contact-free mixed scene must remain contact-free");

    // Moving only a rigid body must invalidate the snapshot and expose its
    // new particle overlap while the particle transform remains unchanged.
    overlap_b.position = {100.0, 100.0};
    if (!pipeline.solve_against_rigid_bodies(
            far_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        particle_rigid_contacts.size() != 1)
        throw std::runtime_error(
            "Rigid-body transform changes must invalidate the mixed no-contact cache");
    overlap_b.position = {0.2, 0.0};
    if (!pipeline.solve_against_rigid_bodies(
            far_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        !particle_rigid_contacts.empty())
        throw std::runtime_error("Restored contact-free mixed scene must remain contact-free");

    far_particles[0].position = {0.0, 0.8};
    far_particles[0].radius = 0.5;
    if (!pipeline.solve_against_rigid_bodies(
            far_particles, overlapping_rigid_shapes, particle_rigid_contacts) ||
        particle_rigid_contacts.size() != 2)
        throw std::runtime_error(
            "Particle transform changes must invalidate the mixed no-contact cache");

    // Exact coincident centers use a deterministic fallback normal.
    std::vector<piz::Particle> coincident(2);
    coincident[0].radius = 0.5;
    coincident[1].radius = 0.5;
    if (!pipeline.solve(coincident, contacts) || contacts.size() != 1 ||
        !coincident[0].position.is_finite() || !coincident[1].position.is_finite())
        throw std::runtime_error("Coincident particle centers must be resolved deterministically");

    // Invalid particle state must be rejected and must not leak previous contacts.
    isolated.front().radius = std::numeric_limits<double>::quiet_NaN();
    if (pipeline.solve(isolated, contacts) || !contacts.empty())
        throw std::runtime_error("Invalid particle radius must be rejected without stale contacts");
}
