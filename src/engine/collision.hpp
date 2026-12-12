#pragma once

#include "engine/vector2.hpp"

#include <algorithm>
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

} // namespace piz
