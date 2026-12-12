#pragma once

#include "engine/collision.hpp"
#include "engine/rigid_body.hpp"

#include <algorithm>
#include <cmath>

namespace piz {

[[nodiscard]] inline double inverse_mass(const RigidBody2D& body) noexcept {
    return !body.is_static && std::isfinite(body.mass) && body.mass > 0.0
        ? 1.0 / body.mass : 0.0;
}

[[nodiscard]] inline double inverse_inertia(const RigidBody2D& body) noexcept {
    return !body.is_static && std::isfinite(body.moment_of_inertia) &&
           body.moment_of_inertia > 0.0 ? 1.0 / body.moment_of_inertia : 0.0;
}

[[nodiscard]] inline double cross(const Vector2& a, const Vector2& b) noexcept {
    return a.x * b.y - a.y * b.x;
}

[[nodiscard]] inline Vector2 velocity_at_point(const RigidBody2D& body,
                                               const Vector2& point) noexcept {
    const Vector2 radius = point - body.position;
    return body.velocity + Vector2{-body.angular_velocity * radius.y,
                                    body.angular_velocity * radius.x};
}

// Applies a bounded inverse-mass-weighted positional correction.
// The contact normal must point from body a toward body b.
[[nodiscard]] inline bool correct_collision_positions(
    RigidBody2D& a, RigidBody2D& b, const CollisionManifold2D& contact,
    double percent = 0.8, double slop = 0.01) noexcept {
    if (!contact.normal.is_finite() || !contact.point.is_finite() ||
        !std::isfinite(contact.penetration) || contact.penetration < 0.0 ||
        !std::isfinite(percent) || percent < 0.0 || percent > 1.0 ||
        !std::isfinite(slop) || slop < 0.0 ||
        !a.position.is_finite() || !b.position.is_finite())
        return false;

    const double normal_length_sq = contact.normal.length_squared();
    const double inv_mass_a = inverse_mass(a);
    const double inv_mass_b = inverse_mass(b);
    const double total_inv_mass = inv_mass_a + inv_mass_b;
    if (!std::isfinite(normal_length_sq) || normal_length_sq < 1e-20 ||
        !std::isfinite(total_inv_mass) || total_inv_mass <= 0.0)
        return false;

    const double excess_penetration = std::max(contact.penetration - slop, 0.0);
    if (excess_penetration == 0.0 || percent == 0.0) return true;

    const Vector2 normal = contact.normal / std::sqrt(normal_length_sq);
    const double magnitude = percent * excess_penetration / total_inv_mass;
    const Vector2 correction = normal * magnitude;
    a.position = a.position - correction * inv_mass_a;
    b.position += correction * inv_mass_b;
    return a.position.is_finite() && b.position.is_finite();
}

// Applies a normal impulse and Coulomb friction at the contact point.
[[nodiscard]] inline bool resolve_collision_impulse(
    RigidBody2D& a, RigidBody2D& b, const CollisionManifold2D& contact,
    double restitution = 0.0, double friction = 0.5) noexcept {
    const double inv_mass_a = inverse_mass(a);
    const double inv_mass_b = inverse_mass(b);
    const double inv_inertia_a = inverse_inertia(a);
    const double inv_inertia_b = inverse_inertia(b);
    if (!contact.normal.is_finite() || !contact.point.is_finite() ||
        !std::isfinite(contact.penetration) || contact.penetration < 0.0 ||
        !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0 ||
        !std::isfinite(friction) || friction < 0.0 ||
        !a.position.is_finite() || !b.position.is_finite() ||
        !a.velocity.is_finite() || !b.velocity.is_finite() ||
        !std::isfinite(a.angular_velocity) || !std::isfinite(b.angular_velocity))
        return false;

    const double normal_length_sq = contact.normal.length_squared();
    const double total_inv_mass = inv_mass_a + inv_mass_b;
    if (normal_length_sq < 1e-20 || !std::isfinite(normal_length_sq) ||
        total_inv_mass <= 0.0) return false;

    const Vector2 normal = contact.normal / std::sqrt(normal_length_sq);
    const Vector2 ra = contact.point - a.position;
    const Vector2 rb = contact.point - b.position;
    const Vector2 relative_velocity = velocity_at_point(b, contact.point) -
                                     velocity_at_point(a, contact.point);
    const double velocity_along_normal = relative_velocity.x * normal.x +
                                         relative_velocity.y * normal.y;
    if (velocity_along_normal >= 0.0) return false;

    const double ra_cross_n = cross(ra, normal);
    const double rb_cross_n = cross(rb, normal);
    const double denominator = total_inv_mass +
        ra_cross_n * ra_cross_n * inv_inertia_a +
        rb_cross_n * rb_cross_n * inv_inertia_b;
    if (!std::isfinite(denominator) || denominator <= 0.0) return false;

    const double j = -(1.0 + restitution) * velocity_along_normal / denominator;
    if (!std::isfinite(j) || j <= 0.0) return false;
    const Vector2 impulse = normal * j;
    a.velocity = a.velocity - impulse * inv_mass_a;
    b.velocity += impulse * inv_mass_b;
    a.angular_velocity -= cross(ra, impulse) * inv_inertia_a;
    b.angular_velocity += cross(rb, impulse) * inv_inertia_b;

    const Vector2 relative_after_normal = velocity_at_point(b, contact.point) -
                                          velocity_at_point(a, contact.point);
    const Vector2 tangent_velocity = relative_after_normal -
        normal * (relative_after_normal.x * normal.x +
                  relative_after_normal.y * normal.y);
    const double tangent_length_sq = tangent_velocity.length_squared();
    if (tangent_length_sq > 1e-20 && std::isfinite(tangent_length_sq)) {
        const Vector2 tangent = tangent_velocity / std::sqrt(tangent_length_sq);
        const double ra_cross_t = cross(ra, tangent);
        const double rb_cross_t = cross(rb, tangent);
        const double tangent_denominator = total_inv_mass +
            ra_cross_t * ra_cross_t * inv_inertia_a +
            rb_cross_t * rb_cross_t * inv_inertia_b;
        if (tangent_denominator > 0.0 && std::isfinite(tangent_denominator)) {
            const Vector2 relative_velocity_after = velocity_at_point(b, contact.point) -
                                                    velocity_at_point(a, contact.point);
            double jt = -(relative_velocity_after.x * tangent.x +
                          relative_velocity_after.y * tangent.y) / tangent_denominator;
            const double max_friction = j * friction;
            jt = std::clamp(jt, -max_friction, max_friction);
            const Vector2 friction_impulse = tangent * jt;
            a.velocity = a.velocity - friction_impulse * inv_mass_a;
            b.velocity += friction_impulse * inv_mass_b;
            a.angular_velocity -= cross(ra, friction_impulse) * inv_inertia_a;
            b.angular_velocity += cross(rb, friction_impulse) * inv_inertia_b;
        }
    }
    return a.velocity.is_finite() && b.velocity.is_finite() &&
           std::isfinite(a.angular_velocity) && std::isfinite(b.angular_velocity);
}


struct ContactImpulseState2D {
    double normal{0.0};
    double tangent{0.0};
    double restitution_target{0.0};
};

[[nodiscard]] inline bool initialize_contact_impulse_state(
    const RigidBody2D& a, const RigidBody2D& b,
    const CollisionManifold2D& contact, double restitution,
    ContactImpulseState2D& state) noexcept {
    if (!contact.normal.is_finite() || !contact.point.is_finite() ||
        !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0)
        return false;
    const double length_sq = contact.normal.length_squared();
    if (!std::isfinite(length_sq) || length_sq < 1e-20) return false;
    const Vector2 normal = contact.normal / std::sqrt(length_sq);
    const Vector2 relative = velocity_at_point(b, contact.point) -
                             velocity_at_point(a, contact.point);
    const double speed = relative.x * normal.x + relative.y * normal.y;
    if (!std::isfinite(speed)) return false;
    state = {};
    // Suppress restitution for low-speed resting contacts to avoid jitter.
    if (speed < -1.0) state.restitution_target = -restitution * speed;
    return true;
}

// Sequential-impulse constraint with accumulated, clamped normal and tangent impulses.
[[nodiscard]] inline bool solve_accumulated_contact_impulse(
    RigidBody2D& a, RigidBody2D& b, const CollisionManifold2D& contact,
    double friction, ContactImpulseState2D& state) noexcept {
    const double inv_mass_a = inverse_mass(a);
    const double inv_mass_b = inverse_mass(b);
    const double inv_inertia_a = inverse_inertia(a);
    const double inv_inertia_b = inverse_inertia(b);
    if (!contact.normal.is_finite() || !contact.point.is_finite() ||
        !std::isfinite(friction) || friction < 0.0 ||
        !std::isfinite(state.normal) || state.normal < 0.0 ||
        !std::isfinite(state.tangent) || !std::isfinite(state.restitution_target) ||
        !a.position.is_finite() || !b.position.is_finite() ||
        !a.velocity.is_finite() || !b.velocity.is_finite() ||
        !std::isfinite(a.angular_velocity) || !std::isfinite(b.angular_velocity))
        return false;

    const double length_sq = contact.normal.length_squared();
    const double total_mass = inv_mass_a + inv_mass_b;
    if (!std::isfinite(length_sq) || length_sq < 1e-20 ||
        !std::isfinite(total_mass) || total_mass <= 0.0) return false;
    const Vector2 normal = contact.normal / std::sqrt(length_sq);
    const Vector2 ra = contact.point - a.position;
    const Vector2 rb = contact.point - b.position;
    const double ra_n = cross(ra, normal);
    const double rb_n = cross(rb, normal);
    const double normal_mass = total_mass + ra_n * ra_n * inv_inertia_a +
                               rb_n * rb_n * inv_inertia_b;
    if (!std::isfinite(normal_mass) || normal_mass <= 0.0) return false;

    Vector2 relative = velocity_at_point(b, contact.point) -
                       velocity_at_point(a, contact.point);
    const double vn = relative.x * normal.x + relative.y * normal.y;
    const double delta_normal = (state.restitution_target - vn) / normal_mass;
    const double old_normal = state.normal;
    state.normal = std::max(0.0, old_normal + delta_normal);
    const double applied_normal = state.normal - old_normal;
    const Vector2 normal_impulse = normal * applied_normal;
    a.velocity = a.velocity - normal_impulse * inv_mass_a;
    b.velocity += normal_impulse * inv_mass_b;
    a.angular_velocity -= cross(ra, normal_impulse) * inv_inertia_a;
    b.angular_velocity += cross(rb, normal_impulse) * inv_inertia_b;

    const Vector2 tangent{-normal.y, normal.x};
    relative = velocity_at_point(b, contact.point) -
               velocity_at_point(a, contact.point);
    const double ra_t = cross(ra, tangent);
    const double rb_t = cross(rb, tangent);
    const double tangent_mass = total_mass + ra_t * ra_t * inv_inertia_a +
                                rb_t * rb_t * inv_inertia_b;
    if (std::isfinite(tangent_mass) && tangent_mass > 0.0) {
        const double vt = relative.x * tangent.x + relative.y * tangent.y;
        const double delta_tangent = -vt / tangent_mass;
        const double max_friction = friction * state.normal;
        const double old_tangent = state.tangent;
        state.tangent = std::clamp(old_tangent + delta_tangent,
                                   -max_friction, max_friction);
        const double applied_tangent = state.tangent - old_tangent;
        const Vector2 friction_impulse = tangent * applied_tangent;
        a.velocity = a.velocity - friction_impulse * inv_mass_a;
        b.velocity += friction_impulse * inv_mass_b;
        a.angular_velocity -= cross(ra, friction_impulse) * inv_inertia_a;
        b.angular_velocity += cross(rb, friction_impulse) * inv_inertia_b;
    }
    return a.velocity.is_finite() && b.velocity.is_finite() &&
           std::isfinite(a.angular_velocity) && std::isfinite(b.angular_velocity);
}

} // namespace piz
