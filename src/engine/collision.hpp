#pragma once

#include "engine/vector2.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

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
    std::array<Vector2, 2> contact_points{};
    std::uint8_t point_count{0};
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


struct SweepHit2D {
    double time{1.0};
    Vector2 normal{};
};

// Sweeps two axis-aligned boxes over one normalized frame interval.
// Discrete overlap at the start is intentionally left to collide(); this
// routine reports only a new impact caused by relative translation.
[[nodiscard]] inline bool sweep_aabb(
    const Aabb2D& a, const Aabb2D& b,
    const Vector2& displacement_a, const Vector2& displacement_b,
    SweepHit2D& hit) noexcept {
    if (!is_valid(a) || !is_valid(b) ||
        !displacement_a.is_finite() || !displacement_b.is_finite())
        return false;

    const double overlap_x = std::min(a.max.x, b.max.x) -
                             std::max(a.min.x, b.min.x);
    const double overlap_y = std::min(a.max.y, b.max.y) -
                             std::max(a.min.y, b.min.y);
    if (overlap_x >= 0.0 && overlap_y >= 0.0) return false;

    const Vector2 relative = displacement_b - displacement_a;
    double entry_x = -INFINITY;
    double exit_x = INFINITY;
    double entry_y = -INFINITY;
    double exit_y = INFINITY;

    if (relative.x > 0.0) {
        entry_x = (a.min.x - b.max.x) / relative.x;
        exit_x = (a.max.x - b.min.x) / relative.x;
    } else if (relative.x < 0.0) {
        entry_x = (a.max.x - b.min.x) / relative.x;
        exit_x = (a.min.x - b.max.x) / relative.x;
    } else if (b.max.x < a.min.x || b.min.x > a.max.x) {
        return false;
    }

    if (relative.y > 0.0) {
        entry_y = (a.min.y - b.max.y) / relative.y;
        exit_y = (a.max.y - b.min.y) / relative.y;
    } else if (relative.y < 0.0) {
        entry_y = (a.max.y - b.min.y) / relative.y;
        exit_y = (a.min.y - b.max.y) / relative.y;
    } else if (b.max.y < a.min.y || b.min.y > a.max.y) {
        return false;
    }

    const double entry_time = std::max(entry_x, entry_y);
    const double exit_time = std::min(exit_x, exit_y);
    if (!std::isfinite(entry_time) || !std::isfinite(exit_time) ||
        entry_time < 0.0 || entry_time > 1.0 || entry_time > exit_time)
        return false;

    hit.time = entry_time;
    if (entry_x > entry_y)
        hit.normal = relative.x > 0.0 ? Vector2{-1.0, 0.0}
                                      : Vector2{1.0, 0.0};
    else
        hit.normal = relative.y > 0.0 ? Vector2{0.0, -1.0}
                                      : Vector2{0.0, 1.0};
    return hit.normal.is_finite();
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
    manifold.contact_points[0] = manifold.point;
    manifold.point_count = 1;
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
    manifold.contact_points[0] = manifold.point;
    manifold.point_count = 1;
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
    bool best_axis_from_a = true;

    const auto test_axis = [&](const Vector2& axis, bool from_a) noexcept {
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
            best_axis_from_a = from_a;
        }
        return true;
    };

    for (const auto& axis : axes_a)
        if (!test_axis(axis, true)) return false;
    for (const auto& axis : axes_b)
        if (!test_axis(axis, false)) return false;

    // Clip the incident edge against the reference face selected by SAT.
    const bool reference_is_a = best_axis_from_a;
    const OrientedBox2D& reference = reference_is_a ? a : b;
    const OrientedBox2D& incident = reference_is_a ? b : a;
    const auto& reference_axes = reference_is_a ? axes_a : axes_b;
    const auto& incident_axes = reference_is_a ? axes_b : axes_a;
    const Vector2 reference_normal = reference_is_a ? best_axis : best_axis * -1.0;

    const std::size_t reference_axis_index =
        std::abs(reference_normal.x * reference_axes[0].x +
                 reference_normal.y * reference_axes[0].y) >=
        std::abs(reference_normal.x * reference_axes[1].x +
                 reference_normal.y * reference_axes[1].y) ? 0U : 1U;
    const std::size_t reference_tangent_index = 1U - reference_axis_index;
    const Vector2 reference_axis = reference_axes[reference_axis_index];
    const Vector2 reference_tangent = reference_axes[reference_tangent_index];
    const double reference_sign =
        reference_normal.x * reference_axis.x +
        reference_normal.y * reference_axis.y >= 0.0 ? 1.0 : -1.0;
    const double reference_extent = reference_axis_index == 0U
        ? reference.half_extents.x : reference.half_extents.y;
    const double tangent_extent = reference_tangent_index == 0U
        ? reference.half_extents.x : reference.half_extents.y;
    const Vector2 reference_face_center =
        reference.center + reference_axis * (reference_sign * reference_extent);

    const std::size_t incident_axis_index =
        std::abs(reference_normal.x * incident_axes[0].x +
                 reference_normal.y * incident_axes[0].y) >=
        std::abs(reference_normal.x * incident_axes[1].x +
                 reference_normal.y * incident_axes[1].y) ? 0U : 1U;
    const std::size_t incident_tangent_index = 1U - incident_axis_index;
    const Vector2 incident_axis = incident_axes[incident_axis_index];
    const Vector2 incident_tangent = incident_axes[incident_tangent_index];
    const double incident_sign =
        reference_normal.x * incident_axis.x +
        reference_normal.y * incident_axis.y > 0.0 ? -1.0 : 1.0;
    const double incident_extent = incident_axis_index == 0U
        ? incident.half_extents.x : incident.half_extents.y;
    const double incident_tangent_extent = incident_tangent_index == 0U
        ? incident.half_extents.x : incident.half_extents.y;
    const Vector2 incident_face_center =
        incident.center + incident_axis * (incident_sign * incident_extent);
    const Vector2 clipped_start =
        incident_face_center - incident_tangent * incident_tangent_extent;
    const Vector2 clipped_end =
        incident_face_center + incident_tangent * incident_tangent_extent;

    const double center_projection =
        reference_tangent.x * reference_face_center.x +
        reference_tangent.y * reference_face_center.y;
    const double lower = center_projection - tangent_extent;
    const double upper = center_projection + tangent_extent;
    const double p0 = reference_tangent.x * clipped_start.x +
                      reference_tangent.y * clipped_start.y;
    const double p1 = reference_tangent.x * clipped_end.x +
                      reference_tangent.y * clipped_end.y;
    const double segment_delta = p1 - p0;
    double t_min = 0.0;
    double t_max = 1.0;
    if (std::abs(segment_delta) > 1e-12) {
        const double t0 = (lower - p0) / segment_delta;
        const double t1 = (upper - p0) / segment_delta;
        t_min = std::max(0.0, std::min(t0, t1));
        t_max = std::min(1.0, std::max(t0, t1));
    } else if (p0 < lower - 1e-10 || p0 > upper + 1e-10) {
        t_max = -1.0;
    }

    manifold.normal = best_axis;
    manifold.penetration = minimum_overlap;
    manifold.point_count = 0;
    if (t_min <= t_max) {
        const double clip_parameters[2]{t_min, t_max};
        for (double t : clip_parameters) {
            const Vector2 incident_point =
                clipped_start + (clipped_end - clipped_start) * t;
            const Vector2 from_reference =
                incident_point - reference_face_center;
            const double separation =
                from_reference.x * reference_normal.x +
                from_reference.y * reference_normal.y;
            if (separation <= 1e-8 && manifold.point_count < 2) {
                const Vector2 point =
                    incident_point - reference_normal * (separation * 0.5);
                if (manifold.point_count == 0 ||
                    (point - manifold.contact_points[0]).length_squared() > 1e-18) {
                    manifold.contact_points[manifold.point_count++] = point;
                }
            }
        }
    }
    if (manifold.point_count == 0) {
        const auto support = [](const OrientedBox2D& box,
                                const std::array<Vector2, 2>& axes,
                                const Vector2& direction) noexcept {
            const double sx =
                (axes[0].x * direction.x + axes[0].y * direction.y) >= 0.0
                    ? box.half_extents.x : -box.half_extents.x;
            const double sy =
                (axes[1].x * direction.x + axes[1].y * direction.y) >= 0.0
                    ? box.half_extents.y : -box.half_extents.y;
            return box.center + axes[0] * sx + axes[1] * sy;
        };
        manifold.contact_points[0] =
            (support(a, axes_a, best_axis) +
             support(b, axes_b, best_axis * -1.0)) * 0.5;
        manifold.point_count = 1;
    }
    manifold.point = manifold.contact_points[0];
    if (manifold.point_count == 2)
        manifold.point = (manifold.contact_points[0] +
                          manifold.contact_points[1]) * 0.5;
    return manifold.point.is_finite() &&
        manifold.contact_points[0].is_finite() &&
        (manifold.point_count < 2 || manifold.contact_points[1].is_finite()) &&
        std::isfinite(manifold.penetration);
}

} // namespace piz
