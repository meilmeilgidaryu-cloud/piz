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
        auto& proxies = detect_proxies_scratch_;
        auto& by_id = detect_by_id_scratch_;
        proxies.clear();
        by_id.clear();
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

        auto& pairs = detect_pairs_scratch_;
        pairs.clear();
        if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_scratch_)) return false;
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

        auto& by_id = solve_by_id_scratch_;
        by_id.clear();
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
        auto& solve_states = solve_states_scratch_;
        solve_states.clear();
        solve_states.resize(contacts.size());
        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
            const auto& contact = contacts[contact_index];
            auto* body_a = find_body(contact.body_a);
            auto* body_b = find_body(contact.body_b);
            if (contact.body_a >= contact.body_b || body_a == nullptr || body_b == nullptr ||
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
            solve_states[contact_index].body_a = body_a;
            solve_states[contact_index].body_b = body_b;
        }

        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
            const auto& contact = contacts[contact_index];
            const std::size_t point_count = contact.manifold.point_count == 0
                ? 1U : static_cast<std::size_t>(contact.manifold.point_count);
            for (std::size_t point_index = 0; point_index < point_count; ++point_index) {
                CollisionManifold2D point_contact = contact.manifold;
                if (contact.manifold.point_count != 0)
                    point_contact.point = contact.manifold.contact_points[point_index];
                if (!initialize_contact_impulse_state(
                        *solve_states[contact_index].body_a,
                        *solve_states[contact_index].body_b,
                        point_contact, restitution,
                        solve_states[contact_index].impulses[point_index]))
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
                            *solve_states[contact_index].body_a,
                            *solve_states[contact_index].body_b,
                            point_contact, friction,
                            solve_states[contact_index].impulses[point_index]))
                        return false;
                }
            }
        }
        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
            if (!correct_collision_positions(
                    *solve_states[contact_index].body_a,
                    *solve_states[contact_index].body_b,
                    contacts[contact_index].manifold, correction_percent, penetration_slop))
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

        auto& proxies = static_sweep_proxies_scratch_;
        auto& by_id = static_sweep_by_id_scratch_;
        proxies.clear();
        by_id.clear();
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

        auto& pairs = static_sweep_pairs_scratch_;
        pairs.clear();
        if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_scratch_)) return false;
        auto& candidates = static_sweep_candidates_scratch_;
        candidates.clear();
        candidates.resize(bodies.size());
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

        auto& proxies = dynamic_sweep_proxies_scratch_;
        auto& by_id = dynamic_sweep_by_id_scratch_;
        proxies.clear();
        by_id.clear();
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

        auto& pairs = dynamic_sweep_pairs_scratch_;
        pairs.clear();
        if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_scratch_)) return false;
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


    // Advances translational motion through a globally time-ordered sequence of
    // impacts. Velocities must already include this step's force integration;
    // positions remain at their pre-step transforms on entry.
    [[nodiscard]] bool advance_time_ordered_sweeps(
        const std::vector<CollisionBody2D>& bodies,
        const std::vector<Aabb2D>& initial_bounds,
        const std::vector<double>& initial_angles,
        double delta_seconds,
        double restitution = 0.0,
        double friction = 0.5) const {
        if (bodies.size() != initial_bounds.size() ||
            bodies.size() != initial_angles.size() ||
            !std::isfinite(delta_seconds) || delta_seconds <= 0.0 ||
            !std::isfinite(restitution) || restitution < 0.0 || restitution > 1.0 ||
            !std::isfinite(friction) || friction < 0.0)
            return false;

        auto& by_id = scheduler_by_id_scratch_;
        by_id.clear();
        by_id.reserve(bodies.size());
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            if (bodies[i].body == nullptr || !is_valid(initial_bounds[i]) ||
                !bodies[i].body->position.is_finite() ||
                !bodies[i].body->velocity.is_finite() ||
                !std::isfinite(initial_angles[i]) ||
                !std::isfinite(bodies[i].body->angular_velocity))
                return false;
            by_id.emplace_back(bodies[i].id, i);
        }
        std::sort(by_id.begin(), by_id.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (std::size_t i = 1; i < by_id.size(); ++i)
            if (by_id[i - 1].first == by_id[i].first) return false;

        const auto bounds_at = [&](std::size_t i) {
            const Vector2 offset = bodies[i].body->position -
                                   initial_bounds[i].min -
                                   Vector2{(initial_bounds[i].max.x - initial_bounds[i].min.x) * 0.5,
                                           (initial_bounds[i].max.y - initial_bounds[i].min.y) * 0.5};
            return Aabb2D{initial_bounds[i].min + offset,
                          initial_bounds[i].max + offset};
        };

        // Retain broadphase storage across collision events and simulation steps.
        // A pipeline instance is intentionally single-threaded/non-reentrant.
        auto& proxies = scheduler_proxies_scratch_;
        auto& pairs = scheduler_pairs_scratch_;
        proxies.reserve(bodies.size());
        pairs.reserve(bodies.size());

        double remaining = delta_seconds;
        const std::size_t event_limit = std::min<std::size_t>(
            4096, std::max<std::size_t>(32, bodies.size() * bodies.size() * 4));
        std::size_t event_count = 0;
        while (remaining > 1e-12) {
            proxies.clear();
            for (std::size_t i = 0; i < bodies.size(); ++i) {
                const Aabb2D current = bounds_at(i);
                const auto& body = *bodies[i].body;
                const Vector2 displacement = body.is_static
                    ? Vector2{} : body.velocity * remaining;
                const Aabb2D swept{
                    {std::min(current.min.x, current.min.x + displacement.x),
                     std::min(current.min.y, current.min.y + displacement.y)},
                    {std::max(current.max.x, current.max.x + displacement.x),
                     std::max(current.max.y, current.max.y + displacement.y)}};
                proxies.push_back({bodies[i].id, swept});
            }

            pairs.clear();
            if (!broadphase_.compute_pairs(proxies, pairs, broadphase_workspace_scratch_)) return false;
            bool found = false;
            double earliest_seconds = remaining;
            std::size_t hit_a = 0;
            std::size_t hit_b = 0;
            Vector2 hit_normal{};
            for (const auto& pair : pairs) {
                const auto ia_it = std::lower_bound(
                    by_id.begin(), by_id.end(), pair.first,
                    [](const auto& item, std::uint32_t id) { return item.first < id; });
                const auto ib_it = std::lower_bound(
                    by_id.begin(), by_id.end(), pair.second,
                    [](const auto& item, std::uint32_t id) { return item.first < id; });
                if (ia_it == by_id.end() || ib_it == by_id.end() ||
                    ia_it->first != pair.first || ib_it->first != pair.second)
                    return false;
                const std::size_t ia = ia_it->second;
                const std::size_t ib = ib_it->second;
                const auto& a = *bodies[ia].body;
                const auto& b = *bodies[ib].body;
                if ((a.is_static && b.is_static) ||
                    std::abs(a.angular_velocity) > 1e-10 ||
                    std::abs(b.angular_velocity) > 1e-10)
                    continue;

                SweepHit2D hit;
                if (!sweep_aabb(bounds_at(ia), bounds_at(ib),
                                a.is_static ? Vector2{} : a.velocity * remaining,
                                b.is_static ? Vector2{} : b.velocity * remaining, hit))
                    continue;
                const double candidate_seconds = hit.time * remaining;
                const Vector2 center_delta = b.position - a.position;
                Vector2 normal = hit.normal;
                if (normal.x * center_delta.x + normal.y * center_delta.y < 0.0)
                    normal = normal * -1.0;
                const double relative_speed =
                    (b.velocity.x - a.velocity.x) * normal.x +
                    (b.velocity.y - a.velocity.y) * normal.y;
                if (relative_speed >= -1e-12) continue;
                if (!found || candidate_seconds < earliest_seconds - 1e-12) {
                    found = true;
                    earliest_seconds = candidate_seconds;
                    hit_a = ia;
                    hit_b = ib;
                    hit_normal = normal;
                }
            }

            const double advance_seconds = found ? earliest_seconds : remaining;
            for (const auto& entry : bodies) {
                auto& body = *entry.body;
                if (!body.is_static)
                    body.position += body.velocity * advance_seconds;
            }
            remaining -= advance_seconds;
            if (!found) break;

            auto& a = *bodies[hit_a].body;
            auto& b = *bodies[hit_b].body;
            const Aabb2D impact_a = bounds_at(hit_a);
            const Aabb2D impact_b = bounds_at(hit_b);
            const Vector2 contact_point{
                (std::max(impact_a.min.x, impact_b.min.x) +
                 std::min(impact_a.max.x, impact_b.max.x)) * 0.5,
                (std::max(impact_a.min.y, impact_b.min.y) +
                 std::min(impact_a.max.y, impact_b.max.y)) * 0.5};
            const double inv_a = inverse_mass(a);
            const double inv_b = inverse_mass(b);
            const double inv_i_a = inverse_inertia(a);
            const double inv_i_b = inverse_inertia(b);
            const Vector2 ra = contact_point - a.position;
            const Vector2 rb = contact_point - b.position;
            const double ra_n = cross(ra, hit_normal);
            const double rb_n = cross(rb, hit_normal);
            const double denominator = inv_a + inv_b +
                ra_n * ra_n * inv_i_a + rb_n * rb_n * inv_i_b;
            const Vector2 relative_velocity =
                velocity_at_point(b, contact_point) -
                velocity_at_point(a, contact_point);
            const double relative_speed =
                relative_velocity.x * hit_normal.x +
                relative_velocity.y * hit_normal.y;
            if (relative_speed < 0.0 && denominator > 0.0) {
                const double magnitude =
                    -(1.0 + restitution) * relative_speed / denominator;
                const Vector2 impulse = hit_normal * magnitude;
                a.velocity = a.velocity - impulse * inv_a;
                b.velocity += impulse * inv_b;
                a.angular_velocity -= cross(ra, impulse) * inv_i_a;
                b.angular_velocity += cross(rb, impulse) * inv_i_b;

                // Coulomb friction is solved at the same impact point. Recompute
                // relative velocity after the normal impulse, then clamp the
                // tangential impulse to the normal impulse's friction cone.
                const Vector2 post_normal_relative =
                    velocity_at_point(b, contact_point) -
                    velocity_at_point(a, contact_point);
                Vector2 tangent = post_normal_relative -
                    hit_normal * (post_normal_relative.x * hit_normal.x +
                                  post_normal_relative.y * hit_normal.y);
                const double tangent_length = std::sqrt(tangent.length_squared());
                if (friction > 0.0 && tangent_length > 1e-12) {
                    tangent = tangent / tangent_length;
                    const double ra_t = cross(ra, tangent);
                    const double rb_t = cross(rb, tangent);
                    const double tangent_denominator = inv_a + inv_b +
                        ra_t * ra_t * inv_i_a + rb_t * rb_t * inv_i_b;
                    if (tangent_denominator > 0.0) {
                        double tangent_magnitude = -(
                            post_normal_relative.x * tangent.x +
                            post_normal_relative.y * tangent.y) /
                            tangent_denominator;
                        const double maximum_friction = friction * magnitude;
                        tangent_magnitude = std::clamp(
                            tangent_magnitude, -maximum_friction, maximum_friction);
                        const Vector2 friction_impulse = tangent * tangent_magnitude;
                        a.velocity = a.velocity - friction_impulse * inv_a;
                        b.velocity += friction_impulse * inv_b;
                        a.angular_velocity -= cross(ra, friction_impulse) * inv_i_a;
                        b.angular_velocity += cross(rb, friction_impulse) * inv_i_b;
                    }
                }
            }
            if (!a.position.is_finite() || !b.position.is_finite() ||
                !a.velocity.is_finite() || !b.velocity.is_finite())
                return false;
            if (++event_count >= event_limit && remaining > 1e-12)
                return false;
        }

        // Angular motion is integrated after the translational CCD pass. Any
        // body rotating during this step is conservatively excluded from sweeps.
        for (const auto& entry : bodies) {
            auto& body = *entry.body;
            if (!body.is_static) {
                body.angle_radians += body.angular_velocity * delta_seconds;
                if (!std::isfinite(body.angle_radians))
                    return false;
            }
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
    struct ContactSolveState {
        RigidBody2D* body_a{nullptr};
        RigidBody2D* body_b{nullptr};
        std::array<ContactImpulseState2D, 2> impulses{};
    };

    struct StaticSweepCandidate {
        double time{1.0};
        Vector2 normal{};
        std::size_t static_index{static_cast<std::size_t>(-1)};
        bool hit{false};
    };

    UniformGridBroadphase2D broadphase_;
    mutable BroadphaseWorkspace2D broadphase_workspace_scratch_;
    // Scratch buffers are retained across calls to avoid per-step heap churn.
    // A pipeline instance is intentionally single-threaded/non-reentrant.
    mutable std::vector<BroadphaseProxy2D> detect_proxies_scratch_;
    mutable std::vector<std::pair<std::uint32_t, const CollisionBody2D*>> detect_by_id_scratch_;
    mutable std::vector<BroadphasePair2D> detect_pairs_scratch_;
    mutable std::vector<std::pair<std::uint32_t, RigidBody2D*>> solve_by_id_scratch_;
    mutable std::vector<ContactSolveState> solve_states_scratch_;
    mutable std::vector<BroadphaseProxy2D> static_sweep_proxies_scratch_;
    mutable std::vector<std::pair<std::uint32_t, std::size_t>> static_sweep_by_id_scratch_;
    mutable std::vector<BroadphasePair2D> static_sweep_pairs_scratch_;
    mutable std::vector<StaticSweepCandidate> static_sweep_candidates_scratch_;
    mutable std::vector<BroadphaseProxy2D> dynamic_sweep_proxies_scratch_;
    mutable std::vector<std::pair<std::uint32_t, std::size_t>> dynamic_sweep_by_id_scratch_;
    mutable std::vector<BroadphasePair2D> dynamic_sweep_pairs_scratch_;
    mutable std::vector<std::pair<std::uint32_t, std::size_t>> scheduler_by_id_scratch_;
    mutable std::vector<BroadphaseProxy2D> scheduler_proxies_scratch_;
    mutable std::vector<BroadphasePair2D> scheduler_pairs_scratch_;
};

} // namespace piz
