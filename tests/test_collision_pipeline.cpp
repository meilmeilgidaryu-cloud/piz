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


    // A fast dynamic AABB crossing a static obstacle must be rewound to TOI.
    piz::RigidBody2D wall;
    wall.position = {0.0, 0.0};
    wall.is_static = true;
    piz::RigidBody2D bullet;
    bullet.position = {-5.0, 0.0};
    bullet.velocity = {10.0, 0.0};
    std::vector<piz::CollisionBody2D> sweep_bodies{
        {1, {{-0.5, -1.0}, {0.5, 1.0}}, &wall, {0.5, 1.0}, 0.0},
        {2, {{-5.25, -0.25}, {-4.75, 0.25}}, &bullet, {0.25, 0.25}, 0.0}
    };
    const std::vector<piz::Aabb2D> sweep_previous_bounds{
        sweep_bodies[0].bounds, sweep_bodies[1].bounds};
    const std::vector<piz::Vector2> sweep_previous_positions{
        wall.position, bullet.position};
    const std::vector<double> sweep_previous_angles{0.0, 0.0};
    // Model the post-integration state: CCD derives displacement from the
    // previous and current transforms, not from velocity alone.
    bullet.position = {5.0, 0.0};
    sweep_bodies[1].bounds = {{4.75, -0.25}, {5.25, 0.25}};
    if (!pipeline.resolve_static_sweeps(sweep_bodies, sweep_previous_bounds,
                                        sweep_previous_positions,
                                        sweep_previous_angles) ||
        bullet.position.x > -0.749 || bullet.position.x < -0.751 ||
        std::abs(bullet.velocity.x) > 1e-12)
        throw std::runtime_error("Static CCD must stop a fast body at the time of impact");

    // Moving the first (lower-ID) body must apply the same ordered normal impulse.
    piz::RigidBody2D moving_a;
    moving_a.position = {-5.0, 0.0};
    moving_a.velocity = {10.0, 0.0};
    piz::RigidBody2D fixed_b;
    fixed_b.position = {0.0, 0.0};
    fixed_b.is_static = true;
    std::vector<piz::CollisionBody2D> sweep_reversed_ids{
        {1, {{-5.25, -0.25}, {-4.75, 0.25}}, &moving_a, {0.25, 0.25}, 0.0},
        {2, {{-0.5, -1.0}, {0.5, 1.0}}, &fixed_b, {0.5, 1.0}, 0.0}
    };
    const std::vector<piz::Aabb2D> reversed_previous_bounds{
        sweep_reversed_ids[0].bounds, sweep_reversed_ids[1].bounds};
    const std::vector<piz::Vector2> reversed_previous_positions{
        moving_a.position, fixed_b.position};
    moving_a.position = {5.0, 0.0};
    sweep_reversed_ids[0].bounds = {{4.75, -0.25}, {5.25, 0.25}};
    if (!pipeline.resolve_static_sweeps(sweep_reversed_ids,
                                        reversed_previous_bounds,
                                        reversed_previous_positions,
                                        sweep_previous_angles) ||
        moving_a.position.x > -0.749 || moving_a.position.x < -0.751 ||
        std::abs(moving_a.velocity.x) > 1e-12)
        throw std::runtime_error("Static CCD must preserve impulse direction when the moving body has the lower ID");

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
