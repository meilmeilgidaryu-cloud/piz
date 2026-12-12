#include "engine/collision_pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

void test_collision_pipeline() {
    piz::RigidBody2D left;
    piz::RigidBody2D right;
    left.position = {-0.5, 0.0};
    right.position = {0.5, 0.0};
    left.velocity = {1.0, 0.0};
    right.velocity = {-1.0, 0.0};

    const std::vector<piz::CollisionBody2D> bodies{
        {20, {{-1.0, -0.5}, {0.2, 0.5}}, &left},
        {10, {{-0.2, -0.5}, {1.0, 0.5}}, &right}
    };
    piz::CollisionPipeline2D pipeline(0.5);
    std::vector<piz::CollisionContact2D> contacts;
    if (!pipeline.detect(bodies, contacts) || contacts.size() != 1)
        throw std::runtime_error("Pipeline must detect overlapping AABBs");
    if (contacts.front().body_a != 10 || contacts.front().body_b != 20)
        throw std::runtime_error("Pipeline contacts must be ordered by body ID");
    auto reversed_bodies = bodies;
    std::reverse(reversed_bodies.begin(), reversed_bodies.end());
    std::vector<piz::CollisionContact2D> reordered_contacts;
    if (!pipeline.detect(reversed_bodies, reordered_contacts) ||
        reordered_contacts.size() != contacts.size() ||
        reordered_contacts.front().body_a != contacts.front().body_a ||
        reordered_contacts.front().body_b != contacts.front().body_b)
        throw std::runtime_error("Detection output must be independent of body input order");
    if (!pipeline.solve(bodies, contacts, 2, 1.0, 0.0))
        throw std::runtime_error("Pipeline must solve valid contacts");
    if (std::abs(left.velocity.x + 1.0) > 1e-12 ||
        std::abs(right.velocity.x - 1.0) > 1e-12)
        throw std::runtime_error("Pipeline impulse response is incorrect");
    if (!(left.position.x < -0.5 && right.position.x > 0.5))
        throw std::runtime_error("Pipeline must apply penetration position correction");

    piz::RigidBody2D thin_a;
    piz::RigidBody2D thin_b;
    const double angle = 0.7853981633974483;
    thin_a.position = {-3.0, -2.0};
    thin_b.position = thin_a.position + piz::Vector2{-0.5, 0.5};
    const piz::Vector2 half{2.0, 0.1};
    const auto bounds_for = [&](const piz::RigidBody2D& body) {
        const double c = std::abs(std::cos(angle));
        const double s = std::abs(std::sin(angle));
        const piz::Vector2 world{c * half.x + s * half.y,
                                 s * half.x + c * half.y};
        return piz::Aabb2D{body.position - world, body.position + world};
    };
    const std::vector<piz::CollisionBody2D> rotated_candidates{
        {1, bounds_for(thin_a), &thin_a, half, angle},
        {2, bounds_for(thin_b), &thin_b, half, angle}
    };
    if (!pipeline.detect(rotated_candidates, contacts) || !contacts.empty())
        throw std::runtime_error("OBB narrowphase must reject AABB-only overlap candidates");

    thin_b.position = thin_a.position + piz::Vector2{0.0, 0.1};
    const auto touching_bounds_a = bounds_for(thin_a);
    const auto touching_bounds_b = bounds_for(thin_b);
    const std::vector<piz::CollisionBody2D> overlapping_rotated{
        {1, touching_bounds_a, &thin_a, half, angle},
        {2, touching_bounds_b, &thin_b, half, angle}
    };
    if (!pipeline.detect(overlapping_rotated, contacts) || contacts.size() != 1 ||
        contacts.front().manifold.penetration <= 0.0 ||
        contacts.front().manifold.point_count != 2)
        throw std::runtime_error("OBB narrowphase must produce a two-point manifold for parallel face overlap");

    const std::vector<piz::CollisionBody2D> duplicate_ids{
        {1, {{0.0, 0.0}, {1.0, 1.0}}, &left},
        {1, {{0.5, 0.5}, {1.5, 1.5}}, &right}
    };
    if (pipeline.detect(duplicate_ids, contacts) || !contacts.empty())
        throw std::runtime_error("Pipeline must reject duplicate IDs and clear contacts");

    const std::vector<piz::CollisionBody2D> null_body{
        {1, {{0.0, 0.0}, {1.0, 1.0}}, nullptr}
    };
    if (pipeline.detect(null_body, contacts))
        throw std::runtime_error("Pipeline must reject null body references");
    if (pipeline.solve(bodies, {}, 0))
        throw std::runtime_error("Pipeline must reject zero solver iterations");
    if (pipeline.solve(bodies, {}, 1, 1.5, 0.0))
        throw std::runtime_error("Pipeline must reject invalid restitution");
}
