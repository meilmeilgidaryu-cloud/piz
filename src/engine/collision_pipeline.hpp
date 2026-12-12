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
