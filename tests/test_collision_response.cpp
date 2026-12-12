#include "engine/collision_response.hpp"

#include <cmath>
#include <stdexcept>

void test_collision_response() {
    piz::RigidBody2D a;
    piz::RigidBody2D b;
    a.position = {-0.5, 0.0};
    b.position = {0.5, 0.0};
    a.velocity = {1.0, 0.0};
    b.velocity = {-1.0, 0.0};
    piz::CollisionManifold2D contact{{1.0, 0.0}, {0.0, 0.0}, 0.0};
    if (!piz::resolve_collision_impulse(a, b, contact, 1.0, 0.0))
        throw std::runtime_error("Approaching bodies should receive collision impulse");
    if (std::abs(a.velocity.x + 1.0) > 1e-12 ||
        std::abs(b.velocity.x - 1.0) > 1e-12)
        throw std::runtime_error("Elastic equal-mass collision must exchange velocities");

    // Coulomb friction must reduce tangential slip without exceeding mu * normal impulse.
    piz::RigidBody2D friction_a;
    piz::RigidBody2D friction_b;
    friction_a.position = {-0.5, 0.0};
    friction_b.position = {0.5, 0.0};
    friction_a.velocity = {1.0, 1.0};
    friction_b.velocity = {-1.0, -1.0};
    const piz::CollisionManifold2D friction_contact{{1.0, 0.0}, {0.0, 0.0}, 0.0};
    if (!piz::resolve_collision_impulse(
            friction_a, friction_b, friction_contact, 0.0, 0.25))
        throw std::runtime_error("Frictional contact should resolve approaching bodies");
    const double tangential_slip = std::abs(friction_b.velocity.y - friction_a.velocity.y);
    if (!(tangential_slip < 2.0 && tangential_slip > 0.9))
        throw std::runtime_error("Coulomb friction must reduce slip within its impulse limit");
    if (!friction_a.velocity.is_finite() || !friction_b.velocity.is_finite())
        throw std::runtime_error("Friction response must preserve finite velocities");

    piz::RigidBody2D wall;
    wall.is_static = true;
    piz::RigidBody2D moving;
    moving.position = {0.5, 0.0};
    moving.velocity = {-2.0, 0.0};
    piz::CollisionManifold2D wall_contact{{1.0, 0.0}, {0.0, 0.0}, 0.0};
    if (!piz::resolve_collision_impulse(wall, moving, wall_contact, 0.5, 0.0))
        throw std::runtime_error("Dynamic body should bounce from static body");
    if (std::abs(moving.velocity.x - 1.0) > 1e-12)
        throw std::runtime_error("Restitution against static wall is incorrect");

    piz::RigidBody2D invalid_a;
    piz::RigidBody2D invalid_b;
    piz::CollisionManifold2D invalid_contact{{0.0, 0.0}, {}, 0.0};
    if (piz::resolve_collision_impulse(invalid_a, invalid_b, invalid_contact))
        throw std::runtime_error("Zero collision normal must be rejected");
    if (piz::resolve_collision_impulse(invalid_a, invalid_b, contact, 0.0, -0.1))
        throw std::runtime_error("Negative friction coefficient must be rejected");

    piz::RigidBody2D separating_a;
    piz::RigidBody2D separating_b;
    separating_b.position = {1.0, 0.0};
    separating_a.velocity = {-1.0, 0.0};
    separating_b.velocity = {1.0, 0.0};
    if (piz::resolve_collision_impulse(separating_a, separating_b,
                                       piz::CollisionManifold2D{{1.0,0.0},{0.5,0.0},0.0}))
        throw std::runtime_error("Separating bodies must not receive an impulse");

    piz::RigidBody2D correction_a;
    piz::RigidBody2D correction_b;
    correction_a.position = {0.0, 0.0};
    correction_b.position = {0.5, 0.0};
    const piz::CollisionManifold2D overlap{{1.0, 0.0}, {0.25, 0.0}, 0.5};
    if (!piz::correct_collision_positions(correction_a, correction_b, overlap, 0.8, 0.01))
        throw std::runtime_error("Valid penetration correction must succeed");
    if (!(correction_a.position.x < 0.0 && correction_b.position.x > 0.5))
        throw std::runtime_error("Penetrating bodies must be separated along the normal");
    const double corrected_distance = correction_b.position.x - correction_a.position.x;
    if (corrected_distance <= 0.5)
        throw std::runtime_error("Position correction must increase body separation");

    piz::RigidBody2D fixed_body;
    fixed_body.is_static = true;
    piz::RigidBody2D movable_body;
    movable_body.position = {0.5, 0.0};
    if (!piz::correct_collision_positions(fixed_body, movable_body, overlap, 1.0, 0.0))
        throw std::runtime_error("Static/dynamic correction must succeed");
    if (fixed_body.position.x != 0.0 || movable_body.position.x <= 0.5)
        throw std::runtime_error("Static body must remain fixed during correction");

    const auto before_a = correction_a.position;
    const auto before_b = correction_b.position;
    if (!piz::correct_collision_positions(correction_a, correction_b, overlap, 0.8, 1.0))
        throw std::runtime_error("Slop larger than penetration should be a no-op");
    if (correction_a.position.x != before_a.x || correction_b.position.x != before_b.x)
        throw std::runtime_error("Penetration slop must prevent jitter-sized corrections");

    if (piz::correct_collision_positions(correction_a, correction_b, overlap, 1.1, 0.0))
        throw std::runtime_error("Correction percentage above one must be rejected");
}
