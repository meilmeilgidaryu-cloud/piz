#include "engine/rigid_body.hpp"

#include <cmath>

namespace piz {

void RigidBody2D::apply_force(const Vector2& force) noexcept {
    if (!is_static && force.is_finite()) accumulated_force += force;
}

void RigidBody2D::apply_force_at_point(const Vector2& force,
                                       const Vector2& world_point) noexcept {
    if (is_static || !force.is_finite() || !world_point.is_finite() ||
        !position.is_finite()) return;
    apply_force(force);
    const Vector2 offset = world_point - position;
    apply_torque(offset.x * force.y - offset.y * force.x);
}

void RigidBody2D::apply_torque(double torque) noexcept {
    if (!is_static && std::isfinite(torque)) accumulated_torque += torque;
}

void RigidBody2D::clear_forces() noexcept {
    accumulated_force = {};
    accumulated_torque = 0.0;
}

Vector2 RigidBody2D::linear_acceleration() const noexcept {
    if (is_static || !std::isfinite(mass) || mass <= 0.0 ||
        !accumulated_force.is_finite()) return {};
    return accumulated_force / mass;
}

double RigidBody2D::angular_acceleration() const noexcept {
    if (is_static || !std::isfinite(moment_of_inertia) ||
        moment_of_inertia <= 0.0 || !std::isfinite(accumulated_torque)) return 0.0;
    return accumulated_torque / moment_of_inertia;
}

void RigidBody2D::integrate(double delta_seconds) noexcept {
    if (is_static || !std::isfinite(delta_seconds) || delta_seconds <= 0.0 ||
        !std::isfinite(mass) || mass <= 0.0 ||
        !std::isfinite(moment_of_inertia) || moment_of_inertia <= 0.0 ||
        !position.is_finite() || !velocity.is_finite() ||
        !std::isfinite(angle_radians) || !std::isfinite(angular_velocity) ||
        !accumulated_force.is_finite() || !std::isfinite(accumulated_torque)) {
        clear_forces();
        return;
    }

    velocity += linear_acceleration() * delta_seconds;
    angular_velocity += angular_acceleration() * delta_seconds;
    position += velocity * delta_seconds;
    angle_radians += angular_velocity * delta_seconds;
    clear_forces();
}

} // namespace piz
