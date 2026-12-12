#pragma once

#include "engine/broadphase.hpp"
#include "engine/collision_response.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <vector>

namespace piz {

struct CollisionBody2D {
    std::uint32_t id{0};
    Aabb2D bounds{};
    RigidBody2D* body{nullptr};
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
        proxies.reserve(bodies.size());
        std::map<std::uint32_t, const CollisionBody2D*> by_id;

        for (const auto& entry : bodies) {
            if (entry.body == nullptr || !is_valid(entry.bounds) ||
                !by_id.emplace(entry.id, &entry).second)
                return false;
            proxies.push_back({entry.id, entry.bounds});
        }

        std::vector<BroadphasePair2D> pairs;
        if (!broadphase_.compute_pairs(proxies, pairs)) return false;

        contacts.reserve(pairs.size());
        for (const auto& pair : pairs) {
            CollisionManifold2D manifold{};
            if (collide(by_id.at(pair.first)->bounds,
                        by_id.at(pair.second)->bounds, manifold))
                contacts.push_back({pair.first, pair.second, manifold});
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

        std::map<std::uint32_t, RigidBody2D*> by_id;
        for (const auto& entry : bodies) {
            if (entry.body == nullptr || !is_valid(entry.bounds) ||
                !by_id.emplace(entry.id, entry.body).second)
                return false;
        }
        for (const auto& contact : contacts) {
            if (contact.body_a >= contact.body_b ||
                by_id.find(contact.body_a) == by_id.end() ||
                by_id.find(contact.body_b) == by_id.end() ||
                !contact.manifold.normal.is_finite() ||
                !contact.manifold.point.is_finite() ||
                !std::isfinite(contact.manifold.penetration) ||
                contact.manifold.penetration < 0.0 ||
                contact.manifold.normal.length_squared() < 1e-20)
                return false;
        }

        for (std::size_t iteration = 0; iteration < iterations; ++iteration) {
            for (const auto& contact : contacts) {
                (void)resolve_collision_impulse(
                    *by_id.at(contact.body_a), *by_id.at(contact.body_b),
                    contact.manifold, restitution, friction);
            }
        }
        // Correct penetration once after velocity iterations; contact geometry is a
        // snapshot from detection, so repeated positional passes would over-correct.
        for (const auto& contact : contacts) {
            if (!correct_collision_positions(
                    *by_id.at(contact.body_a), *by_id.at(contact.body_b),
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
