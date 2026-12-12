#include "engine/collision_pipeline.hpp"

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
    if (!pipeline.solve(bodies, contacts, 2, 1.0, 0.0))
        throw std::runtime_error("Pipeline must solve valid contacts");
    if (std::abs(left.velocity.x + 1.0) > 1e-12 ||
        std::abs(right.velocity.x - 1.0) > 1e-12)
        throw std::runtime_error("Pipeline impulse response is incorrect");
    if (!(left.position.x < -0.5 && right.position.x > 0.5))
        throw std::runtime_error("Pipeline must apply penetration position correction");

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
