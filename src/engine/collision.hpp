#pragma once

#include "engine/vector2.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace piz {

struct CircleShape2D {
    Vector2 center{};
    double radius{0.5};
};

struct Aabb2D {
    Vector2 min{};
    Vector2 max{};
};

struct OrientedBox2D {
    Vector2 center{};
    Vector2 half_extents{0.5, 0.5};
    double angle_radians{0.0};
};

struct CollisionManifold2D {
    Vector2 normal{};
    Vector2 point{};
    double penetration{0.0};
};

[[nodiscard]] inline bool is_valid(const CircleShape2D& circle) noexcept {
    return circle.center.is_finite() && std::isfinite(circle.radius) &&
           circle.radius >= 0.0;
}

[[nodiscard]] inline bool is_valid(const Aabb2D& box) noexcept {
    return box.min.is_finite() && box.max.is_finite() &&
           box.min.x <= box.max.x && box.min.y <= box.max.y;
}

[[nodiscard]] inline bool is_valid(const OrientedBox2D& box) noexcept {
    return box.center.is_finite() && box.half_extents.is_finite() &&
           box.half_extents.x > 0.0 && box.half_extents.y > 0.0 &&
           std::isfinite(box.angle_radians);
}

[[nodiscard]] inline bool collide(const CircleShape2D& a,
                                  const CircleShape2D& b,
                                  CollisionManifold2D& manifold) noexcept {
    if (!is_valid(a) || !is_valid(b)) return false;

    const Vector2 delta = b.center - a.center;
    const double distance_squared = delta.length_squared();
    const double radius_sum = a.radius + b.radius;
    if (!std::isfinite(distance_squared) || distance_squared > radius_sum * radius_sum)
        return false;

    const double distance = std::sqrt(distance_squared);
    manifold.normal = distance > 1e-12 ? delta / distance : Vector2{1.0, 0.0};
    manifold.penetration = radius_sum - distance;
    manifold.point = a.center + manifold.normal * (a.radius - manifold.penetration * 0.5);
    return true;
}

[[nodiscard]] inline bool collide(const Aabb2D& a, const Aabb2D& b,
                                  CollisionManifold2D& manifold) noexcept {
    if (!is_valid(a) || !is_valid(b)) return false;

    const double overlap_x = std::min(a.max.x, b.max.x) - std::max(a.min.x, b.min.x);
    const double overlap_y = std::min(a.max.y, b.max.y) - std::max(a.min.y, b.min.y);
    if (overlap_x < 0.0 || overlap_y < 0.0) return false;

    const Vector2 center_a{(a.min.x + a.max.x) * 0.5, (a.min.y + a.max.y) * 0.5};
    const Vector2 center_b{(b.min.x + b.max.x) * 0.5, (b.min.y + b.max.y) * 0.5};
    if (overlap_x <= overlap_y) {
        manifold.normal = {center_b.x >= center_a.x ? 1.0 : -1.0, 0.0};
        manifold.penetration = overlap_x;
    } else {
        manifold.normal = {0.0, center_b.y >= center_a.y ? 1.0 : -1.0};
        manifold.penetration = overlap_y;
    }
    const Vector2 overlap_min{std::max(a.min.x, b.min.x), std::max(a.min.y, b.min.y)};
    const Vector2 overlap_max{std::min(a.max.x, b.max.x), std::min(a.max.y, b.max.y)};
    manifold.point = (overlap_min + overlap_max) * 0.5;
    return true;
}

[[nodiscard]] inline bool collide(const OrientedBox2D& a,
                                  const OrientedBox2D& b,
                                  CollisionManifold2D& manifold) noexcept {
    if (!is_valid(a) || !is_valid(b)) return false;

    const auto axes_for = [](double angle) noexcept {
        const double c = std::cos(angle);
        const double s = std::sin(angle);
        return std::array<Vector2, 2>{{{c, s}, {-s, c}}};
    };
    const auto axes_a = axes_for(a.angle_radians);
    const auto axes_b = axes_for(b.angle_radians);
    const Vector2 delta = b.center - a.center;
    double minimum_overlap = INFINITY;
    Vector2 best_axis{1.0, 0.0};

    const auto test_axis = [&](const Vector2& axis) noexcept {
        const double distance = std::abs(delta.x * axis.x + delta.y * axis.y);
        const double radius_a =
            a.half_extents.x * std::abs(axes_a[0].x * axis.x + axes_a[0].y * axis.y) +
            a.half_extents.y * std::abs(axes_a[1].x * axis.x + axes_a[1].y * axis.y);
        const double radius_b =
            b.half_extents.x * std::abs(axes_b[0].x * axis.x + axes_b[0].y * axis.y) +
            b.half_extents.y * std::abs(axes_b[1].x * axis.x + axes_b[1].y * axis.y);
        const double overlap = radius_a + radius_b - distance;
        if (!std::isfinite(overlap) || overlap < 0.0) return false;
        if (overlap < minimum_overlap) {
            minimum_overlap = overlap;
            best_axis = (delta.x * axis.x + delta.y * axis.y) >= 0.0
                ? axis : axis * -1.0;
        }
        return true;
    };

    for (const auto& axis : axes_a)
        if (!test_axis(axis)) return false;
    for (const auto& axis : axes_b)
        if (!test_axis(axis)) return false;

    const auto support = [](const OrientedBox2D& box,
                            const std::array<Vector2, 2>& axes,
                            const Vector2& direction) noexcept {
        const double sx = (axes[0].x * direction.x + axes[0].y * direction.y) >= 0.0
            ? box.half_extents.x : -box.half_extents.x;
        const double sy = (axes[1].x * direction.x + axes[1].y * direction.y) >= 0.0
            ? box.half_extents.y : -box.half_extents.y;
        return box.center + axes[0] * sx + axes[1] * sy;
    };

    manifold.normal = best_axis;
    manifold.penetration = minimum_overlap;
    manifold.point = (support(a, axes_a, best_axis) +
                      support(b, axes_b, best_axis * -1.0)) * 0.5;
    return manifold.point.is_finite() && std::isfinite(manifold.penetration);
}

} // namespace piz
