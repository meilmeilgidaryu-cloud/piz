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

    piz::RigidBody2D separating_a;
    piz::RigidBody2D separating_b;
    separating_b.position = {1.0, 0.0};
    separating_a.velocity = {-1.0, 0.0};
    separating_b.velocity = {1.0, 0.0};
    if (piz::resolve_collision_impulse(separating_a, separating_b,
                                       piz::CollisionManifold2D{{1.0,0.0},{0.5,0.0},0.0}))
        throw std::runtime_error("Separating bodies must not receive an impulse");
}
