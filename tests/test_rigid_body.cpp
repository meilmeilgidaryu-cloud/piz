#include "engine/rigid_body.hpp"

#include <cmath>
#include <stdexcept>

void test_rigid_body() {
    piz::RigidBody2D body;
    body.mass = 2.0;
    body.moment_of_inertia = 4.0;
    body.apply_force({4.0, 0.0});
    body.apply_torque(8.0);
    body.integrate(0.5);
    if (std::abs(body.velocity.x - 1.0) > 1e-12)
        throw std::runtime_error("Rigid body linear acceleration");
    if (std::abs(body.position.x - 0.5) > 1e-12)
        throw std::runtime_error("Rigid body semi-implicit position integration");
    if (std::abs(body.angular_velocity - 1.0) > 1e-12)
        throw std::runtime_error("Rigid body angular acceleration");
    if (std::abs(body.angle_radians - 0.5) > 1e-12)
        throw std::runtime_error("Rigid body angle integration");
    if (body.accumulated_force.length_squared() != 0.0 ||
        body.accumulated_torque != 0.0)
        throw std::runtime_error("Rigid body forces must clear after integration");

    piz::RigidBody2D lever;
    lever.apply_force_at_point({0.0, 10.0}, {2.0, 0.0});
    if (std::abs(lever.accumulated_torque - 20.0) > 1e-12)
        throw std::runtime_error("Off-center force must generate torque");

    piz::RigidBody2D fixed;
    fixed.is_static = true;
    fixed.apply_force({100.0, 0.0});
    fixed.apply_torque(100.0);
    fixed.integrate(1.0);
    if (fixed.velocity.length_squared() != 0.0 ||
        fixed.angular_velocity != 0.0)
        throw std::runtime_error("Static body must not move");
}
