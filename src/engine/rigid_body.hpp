#pragma once

#include "engine/vector2.hpp"

namespace piz {

struct RigidBody2D {
    Vector2 position{};
    Vector2 velocity{};
    double angle_radians{0.0};
    double angular_velocity{0.0};
    double mass{1.0};
    double moment_of_inertia{1.0};
    bool is_static{false};

    Vector2 accumulated_force{};
    double accumulated_torque{0.0};

    void apply_force(const Vector2& force) noexcept;
    void apply_force_at_point(const Vector2& force, const Vector2& world_point) noexcept;
    void apply_torque(double torque) noexcept;
    void clear_forces() noexcept;
    [[nodiscard]] Vector2 linear_acceleration() const noexcept;
    [[nodiscard]] double angular_acceleration() const noexcept;
    void integrate(double delta_seconds) noexcept;
};

} // namespace piz
