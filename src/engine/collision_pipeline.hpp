#pragma once

#include "engine/broadphase.hpp"
#include "engine/collision_response.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace piz {

struct CollisionBody2D {
    std::uint32_t id{0};
    Aabb2D bounds{};
    RigidBody2D* body{nullptr};
    Vector2 half_extents{};
    double angle_radians{0.0};

    [[nodiscard]] bool has_oriented_shape() const noexcept {
        return half_extents.x > 0.0 && half_extents.y > 0.0;
    }
};

struct CollisionContact2D {
    std::uint32_t body_a{0};
    std::uint32_t body_b{0};
    CollisionManifold2D manifold{};
};

class CollisionPipeline2D {
public:
    explicit CollisionPipeline2D(double cell_size = 2.0,
                                 std::size_t max_cells_per_body = 4096) noexcept
        : broadphase_(cell_size, max_cells_per_body) {}

    [[nodiscard]] bool detect(const std::vector<CollisionBody2D>& bodies,
                              std::vector<CollisionContact2D>& contacts) const {
        contacts.clear();
        std::vector<BroadphaseProxy2D> proxies;
        std::vector<std::pair<std::uint32_t, const CollisionBody2D*>> by_id;
        proxies.reserve(bodies.size());
        by_id.reserve(bodies.size());
        for (const auto& entry : bodies) {
            if (entry.body == nullptr || !is_valid(entry.bounds) ||
                !std::isfinite(entry.angle_radians) ||
                (entry.has_oriented_shape() &&
                 !is_valid(OrientedBox2D{entry.body->position, entry.half_extents,
                                         entry.angle_radians})) ||
                ((entry.half_extents.x != 0.0 || entry.half_extents.y != 0.0) &&
                 !entry.has_oriented_shape()))
                return false;
            proxies.push_back({entry.id, entry.bounds});
            by_id.emplace_back(entry.id, &entry);
        }
        std::sort(by_id.begin(), by_id.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 1; i < by_id.size(); ++i)
            if (by_id[i - 1].first == by_id[i].first) return false;

        const auto find_body = [&by_id](std::uint32_t id) -> const CollisionBody2D* {
            const auto it = std::lower_bound(
                by_id.begin(), by_id.end(), id,
                [](const auto& entry, std::uint32_t value) { return entry.first < value; });
            return it != by_id.end() && it->first == id ? it->second : nullptr;
        };

        std::vector<BroadphasePair2D> pairs;
        if (!broadphase_.compute_pairs(proxies, pairs)) return false;
        contacts.reserve(pairs.size());
        for (const auto& pair : pairs) {
            const auto* a = find_body(pair.first);
            const auto* b = find_body(pair.second);
            if (a == nullptr || b == nullptr) return false;
            CollisionManifold2D manifold{};
            const bool has_obb = a->has_oriented_shape() && b->has_oriented_shape();
            const bool collided = has_obb
                ? collide(OrientedBox2D{a->body->position, a->half_extents, a->angle_radians},
                          OrientedBox2D{b->body->position, b->half_extents, b->angle_radians},
                          manifold)
                : collide(a->bounds, b->bounds, manifold);
            if (collided) contacts.push_back({pair.first, pair.second, manifold});
        }
        return true;
    }

    [[nodiscard]] bool solve(const std::vector<CollisionBody2D>& bodies,
                             const std::vector<CollisionContact2D>& contacts,
                             std::size_t iterations = 1,
                             double restitution = 0.0,
                             double friction = 0.5,
                             double correction_percent = 0.8,
                             double penetration_slop = 0.01) const {
        if (iterations == 0 || !std::isfinite(restitution) ||
            restitution < 0.0 || restitution > 1.0 ||
            !std::isfinite(friction) || friction < 0.0 ||
            !std::isfinite(correction_percent) ||
            correction_percent < 0.0 || correction_percent > 1.0 ||
            !std::isfinite(penetration_slop) || penetration_slop < 0.0)
            return false;

        std::vector<std::pair<std::uint32_t, RigidBody2D*>> by_id;
        by_id.reserve(bodies.size());
        for (const auto& entry : bodies) {
            if (entry.body == nullptr || !is_valid(entry.bounds)) return false;
            by_id.emplace_back(entry.id, entry.body);
        }
        std::sort(by_id.begin(), by_id.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 1; i < by_id.size(); ++i)
            if (by_id[i - 1].first == by_id[i].first) return false;

        const auto find_body = [&by_id](std::uint32_t id) -> RigidBody2D* {
            const auto it = std::lower_bound(
                by_id.begin(), by_id.end(), id,
                [](const auto& entry, std::uint32_t value) { return entry.first < value; });
            return it != by_id.end() && it->first == id ? it->second : nullptr;
        };
        for (const auto& contact : contacts) {
            if (contact.body_a >= contact.body_b ||
                find_body(contact.body_a) == nullptr || find_body(contact.body_b) == nullptr ||
                !contact.manifold.normal.is_finite() ||
                !contact.manifold.point.is_finite() ||
                !std::isfinite(contact.manifold.penetration) ||
                contact.manifold.penetration < 0.0 ||
                contact.manifold.normal.length_squared() < 1e-20 ||
                static_cast<std::size_t>(contact.manifold.point_count) >
                    contact.manifold.contact_points.size())
                return false;
            for (std::size_t point_index = 0;
                 point_index < static_cast<std::size_t>(contact.manifold.point_count);
                 ++point_index) {
                if (!contact.manifold.contact_points[point_index].is_finite())
                    return false;
            }
        }

        std::vector<std::array<ContactImpulseState2D, 2>> impulse_states(contacts.size());
        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
            const auto& contact = contacts[contact_index];
            const std::size_t point_count = contact.manifold.point_count == 0
                ? 1U : static_cast<std::size_t>(contact.manifold.point_count);
            for (std::size_t point_index = 0; point_index < point_count; ++point_index) {
                CollisionManifold2D point_contact = contact.manifold;
                if (contact.manifold.point_count != 0)
                    point_contact.point = contact.manifold.contact_points[point_index];
                if (!initialize_contact_impulse_state(
                        *find_body(contact.body_a), *find_body(contact.body_b),
                        point_contact, restitution, impulse_states[contact_index][point_index]))
                    return false;
            }
        }

        for (std::size_t iteration = 0; iteration < iterations; ++iteration) {
            for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
                const auto& contact = contacts[contact_index];
                const std::size_t point_count = contact.manifold.point_count == 0
                    ? 1U : static_cast<std::size_t>(contact.manifold.point_count);
                for (std::size_t point_index = 0; point_index < point_count; ++point_index) {
                    CollisionManifold2D point_contact = contact.manifold;
                    if (contact.manifold.point_count != 0)
                        point_contact.point = contact.manifold.contact_points[point_index];
                    if (!solve_accumulated_contact_impulse(
                            *find_body(contact.body_a), *find_body(contact.body_b),
                            point_contact, friction,
                            impulse_states[contact_index][point_index]))
                        return false;
                }
            }
        }
        for (const auto& contact : contacts) {
            if (!correct_collision_positions(
                    *find_body(contact.body_a), *find_body(contact.body_b),
                    contact.manifold, correction_percent, penetration_slop))
                return false;
        }
        return true;
    }


    // Conservative translational CCD against static bodies. Rotating shapes and
    // dynamic-vs-dynamic pairs remain on the discrete solver path.
    [[nodiscard]] bool resolve_static_sweeps(
        const std::vector<CollisionBody2D>& bodies,
        const std::vector<Aabb2D>& previous_bounds,
        const std::vector<Vector2>& previous_positions,
        const std::vector<double>& previous_angles,
        double restitution = 0.0) const {
        if (bodies.size() != previous_bounds.size() ||
            bodies.size() != previous_positions.size() ||
            bodies.size() != previous_angles.size() ||
            !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0)
            return false;

        std::vector<BroadphaseProxy2D> proxies;
        std::vector<std::pair<std::uint32_t, std::size_t>> by_id;
        proxies.reserve(bodies.size());
        by_id.reserve(bodies.size());
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            const auto& entry = bodies[i];
            if (entry.body == nullptr || !is_valid(entry.bounds) ||
                !is_valid(previous_bounds[i]) || !previous_positions[i].is_finite() ||
                !std::isfinite(previous_angles[i]))
                return false;
            const Aabb2D swept{
                {std::min(previous_bounds[i].min.x, entry.bounds.min.x),
                 std::min(previous_bounds[i].min.y, entry.bounds.min.y)},
                {std::max(previous_bounds[i].max.x, entry.bounds.max.x),
                 std::max(previous_bounds[i].max.y, entry.bounds.max.y)}};
            proxies.push_back({entry.id, swept});
            by_id.emplace_back(entry.id, i);
        }
        std::sort(by_id.begin(), by_id.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 1; i < by_id.size(); ++i)
            if (by_id[i - 1].first == by_id[i].first) return false;
        const auto index_of = [&by_id](std::uint32_t id) -> std::size_t {
            const auto it = std::lower_bound(
                by_id.begin(), by_id.end(), id,
                [](const auto& item, std::uint32_t value) { return item.first < value; });
            return it != by_id.end() && it->first == id
                ? it->second : static_cast<std::size_t>(-1);
        };

        std::vector<BroadphasePair2D> pairs;
        if (!broadphase_.compute_pairs(proxies, pairs)) return false;
        struct Candidate {
            double time{1.0};
            Vector2 normal{};
            std::size_t static_index{static_cast<std::size_t>(-1)};
            bool hit{false};
        };
        std::vector<Candidate> candidates(bodies.size());
        for (const auto& pair : pairs) {
            const std::size_t ia = index_of(pair.first);
            const std::size_t ib = index_of(pair.second);
            if (ia == static_cast<std::size_t>(-1) ||
                ib == static_cast<std::size_t>(-1)) return false;
            const auto& a = bodies[ia];
            const auto& b = bodies[ib];
            if (a.body->is_static == b.body->is_static) continue;
            // The slab sweep assumes fixed extents. Skip angular motion rather
            // than treating a rotating OBB's changing AABB as an exact sweep.
            if (std::abs(a.angle_radians - previous_angles[ia]) > 1e-8 ||
                std::abs(b.angle_radians - previous_angles[ib]) > 1e-8)
                continue;
            const Vector2 da = a.body->position - previous_positions[ia];
            const Vector2 db = b.body->position - previous_positions[ib];
            SweepHit2D hit;
            if (!sweep_aabb(previous_bounds[ia], previous_bounds[ib], da, db, hit))
                continue;
            const std::size_t moving_index = a.body->is_static ? ib : ia;
            const std::size_t fixed_index = a.body->is_static ? ia : ib;
            auto& best = candidates[moving_index];
            if (!best.hit || hit.time < best.time) {
                best.time = hit.time;
                best.normal = hit.normal;
                best.static_index = fixed_index;
                best.hit = true;
            }
        }

        for (std::size_t i = 0; i < candidates.size(); ++i) {
            const auto& candidate = candidates[i];
            if (!candidate.hit) continue;
            auto& moving = *bodies[i].body;
            auto& fixed = *bodies[candidate.static_index].body;
            const Vector2 displacement = moving.position - previous_positions[i];
            const double safe_time = std::max(0.0, candidate.time - 1e-7);
            moving.position = previous_positions[i] + displacement * safe_time;
            const Vector2 normal = candidate.normal;
            const double inv_moving = inverse_mass(moving);
            const double inv_fixed = inverse_mass(fixed);
            const bool moving_is_a = bodies[i].id <
                                     bodies[candidate.static_index].id;
            const Vector2 velocity_a = moving_is_a ? moving.velocity : fixed.velocity;
            const Vector2 velocity_b = moving_is_a ? fixed.velocity : moving.velocity;
            const double relative_speed =
                (velocity_b.x - velocity_a.x) * normal.x +
                (velocity_b.y - velocity_a.y) * normal.y;
            const double denominator = inv_moving + inv_fixed;
            if (relative_speed < 0.0 && denominator > 0.0) {
                const double impulse_size =
                    -(1.0 + restitution) * relative_speed / denominator;
                const Vector2 impulse = normal * impulse_size;
                // Candidate normal is always ordered by pair ID (A -> B).
                if (moving_is_a) moving.velocity = moving.velocity - impulse * inv_moving;
                else moving.velocity += impulse * inv_moving;
            }
            if (!moving.position.is_finite() || !moving.velocity.is_finite())
                return false;
        }
        return true;
    }


    // Translational CCD for dynamic-vs-dynamic pairs. This first pass resolves
    // one earliest impact per pair; multi-impact event scheduling and angular
    // sweep support are intentionally deferred.
    [[nodiscard]] bool resolve_dynamic_sweeps(
        const std::vector<CollisionBody2D>& bodies,
        const std::vector<Aabb2D>& previous_bounds,
        const std::vector<Vector2>& previous_positions,
        const std::vector<double>& previous_angles,
        double restitution = 0.0) const {
        if (bodies.size() != previous_bounds.size() ||
            bodies.size() != previous_positions.size() ||
            bodies.size() != previous_angles.size() ||
            !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0)
            return false;

        std::vector<BroadphaseProxy2D> proxies;
        std::vector<std::pair<std::uint32_t, std::size_t>> by_id;
        proxies.reserve(bodies.size());
        by_id.reserve(bodies.size());
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            const auto& entry = bodies[i];
            if (entry.body == nullptr || !is_valid(entry.bounds) ||
                !is_valid(previous_bounds[i]) || !previous_positions[i].is_finite() ||
                !std::isfinite(previous_angles[i]) ||
                !std::isfinite(entry.angle_radians))
                return false;
            const Aabb2D swept{
                {std::min(previous_bounds[i].min.x, entry.bounds.min.x),
                 std::min(previous_bounds[i].min.y, entry.bounds.min.y)},
                {std::max(previous_bounds[i].max.x, entry.bounds.max.x),
                 std::max(previous_bounds[i].max.y, entry.bounds.max.y)}};
            proxies.push_back({entry.id, swept});
            by_id.emplace_back(entry.id, i);
        }
        std::sort(by_id.begin(), by_id.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 1; i < by_id.size(); ++i)
            if (by_id[i - 1].first == by_id[i].first) return false;
        const auto index_of = [&by_id](std::uint32_t id) -> std::size_t {
            const auto it = std::lower_bound(
                by_id.begin(), by_id.end(), id,
                [](const auto& item, std::uint32_t value) { return item.first < value; });
            return it != by_id.end() && it->first == id
                ? it->second : static_cast<std::size_t>(-1);
        };

        std::vector<BroadphasePair2D> pairs;
        if (!broadphase_.compute_pairs(proxies, pairs)) return false;
        for (const auto& pair : pairs) {
            const std::size_t ia = index_of(pair.first);
            const std::size_t ib = index_of(pair.second);
            if (ia == static_cast<std::size_t>(-1) ||
                ib == static_cast<std::size_t>(-1)) return false;
            const auto& a = bodies[ia];
            const auto& b = bodies[ib];
            if (a.body->is_static || b.body->is_static) continue;
            // Swept AABB uses fixed extents; defer rotating shapes to discrete SAT.
            if (std::abs(a.angle_radians - previous_angles[ia]) > 1e-8 ||
                std::abs(b.angle_radians - previous_angles[ib]) > 1e-8)
                continue;

            const Vector2 displacement_a = a.body->position - previous_positions[ia];
            const Vector2 displacement_b = b.body->position - previous_positions[ib];
            SweepHit2D hit;
            if (!sweep_aabb(previous_bounds[ia], previous_bounds[ib],
                            displacement_a, displacement_b, hit))
                continue;

            const double safe_time = std::max(0.0, hit.time - 1e-7);
            a.body->position = previous_positions[ia] + displacement_a * safe_time;
            b.body->position = previous_positions[ib] + displacement_b * safe_time;
            // Enforce the documented A-to-B normal convention from the
            // pre-step center ordering. This also protects impulse direction
            // if a slab-axis tie selects the opposite face.
            Vector2 normal = hit.normal;
            const Vector2 initial_center_delta =
                previous_positions[ib] - previous_positions[ia];
            if (normal.x * initial_center_delta.x +
                normal.y * initial_center_delta.y < 0.0)
                normal = normal * -1.0;
            const double relative_speed =
                (b.body->velocity.x - a.body->velocity.x) * normal.x +
                (b.body->velocity.y - a.body->velocity.y) * normal.y;
            const double inv_a = inverse_mass(*a.body);
            const double inv_b = inverse_mass(*b.body);
            const double denominator = inv_a + inv_b;
            if (relative_speed < 0.0 && denominator > 0.0) {
                const double magnitude =
                    -(1.0 + restitution) * relative_speed / denominator;
                const Vector2 impulse = normal * magnitude;
                a.body->velocity = a.body->velocity - impulse * inv_a;
                b.body->velocity += impulse * inv_b;
            }
            if (!a.body->position.is_finite() || !b.body->position.is_finite() ||
                !a.body->velocity.is_finite() || !b.body->velocity.is_finite())
                return false;
        }
        return true;
    }

    [[nodiscard]] bool step(const std::vector<CollisionBody2D>& bodies,
                            std::vector<CollisionContact2D>& contacts,
                            std::size_t solver_iterations = 1,
                            double restitution = 0.0,
                            double friction = 0.5) const {
        if (!detect(bodies, contacts)) return false;
        return solve(bodies, contacts, solver_iterations, restitution, friction);
    }

private:
    UniformGridBroadphase2D broadphase_;
};

} // namespace piz
