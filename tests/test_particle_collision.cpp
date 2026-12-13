#include "engine/particle_collision.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

void test_particle_collision() {
    piz::ParticleCollisionPipeline2D pipeline(1.0);
    std::vector<piz::Particle> particles(2);
    particles[0].position = {-0.4, 0.0};
    particles[0].velocity = {1.0, 0.0};
    particles[0].radius = 0.5;
    particles[1].position = {0.4, 0.0};
    particles[1].velocity = {-1.0, 0.0};
    particles[1].radius = 0.5;

    std::vector<piz::ParticleContact2D> contacts;
    if (!pipeline.solve(particles, contacts, 1.0, 0.0) || contacts.size() != 1)
        throw std::runtime_error("Overlapping particles must generate one contact");
    if (std::abs(particles[0].velocity.x + 1.0) > 1e-9 ||
        std::abs(particles[1].velocity.x - 1.0) > 1e-9)
        throw std::runtime_error("Equal-mass elastic particle impact must exchange velocities");
    if (std::abs(particles[0].velocity.x + particles[1].velocity.x) > 1e-9 ||
        !(particles[0].position.x < -0.4 && particles[1].position.x > 0.4))
        throw std::runtime_error("Particle collision must conserve momentum and correct overlap");
    if (contacts.front().particle_a != 1 || contacts.front().particle_b != 2 ||
        !contacts.front().point.is_finite() || !contacts.front().normal.is_finite())
        throw std::runtime_error("Particle contact telemetry must be finite and deterministically ordered");

    // A static particle must absorb the normal impulse without changing state.
    piz::Particle fixed;
    fixed.position = {0.0, 0.0};
    fixed.radius = 0.5;
    fixed.is_static = true;
    piz::Particle moving;
    moving.position = {0.8, 0.0};
    moving.velocity = {-1.0, 0.0};
    moving.radius = 0.5;
    std::vector<piz::Particle> static_pair{fixed, moving};
    if (!pipeline.solve(static_pair, contacts, 0.0, 0.0) ||
        contacts.size() != 1 ||
        std::abs(static_pair[0].position.x) > 1e-12 ||
        std::abs(static_pair[0].velocity.x) > 1e-12 ||
        std::abs(static_pair[1].velocity.x) > 1e-9)
        throw std::runtime_error("Static particle collision must preserve the fixed particle");

    // Tangential Coulomb friction is bounded by the normal impulse.
    moving.velocity = {-1.0, 2.0};
    std::vector<piz::Particle> friction_pair{fixed, moving};
    if (!pipeline.solve(friction_pair, contacts, 0.0, 1.0) ||
        friction_pair[1].velocity.y >= 2.0)
        throw std::runtime_error("Particle collision friction must reduce tangential speed");

    // A no-contact frame is cached, but changing collision-relevant state
    // must invalidate the cache and detect the newly dynamic overlapping pair.
    piz::Particle fixed_a;
    piz::Particle fixed_b;
    fixed_a.is_static = true;
    fixed_b.is_static = true;
    std::vector<piz::Particle> unchanged_pair{fixed_a, fixed_b};
    if (!pipeline.solve(unchanged_pair, contacts) || !contacts.empty())
        throw std::runtime_error("Overlapping static particles must not generate solver contacts");
    unchanged_pair[1].is_static = false;
    if (!pipeline.solve(unchanged_pair, contacts) || contacts.size() != 1)
        throw std::runtime_error("Changing static state must invalidate a no-contact cache");

    // Reusing the pipeline with no possible pairs must clear old contacts.
    std::vector<piz::Particle> isolated(1);
    isolated.front().position = {100.0, 100.0};
    if (!pipeline.solve(isolated, contacts) || !contacts.empty())
        throw std::runtime_error("Particle collision pipeline must clear stale contacts");

    // Contact detection must complete before any positional correction.
    std::vector<piz::Particle> contact_triangle(3);
    contact_triangle[0].position = {0.0, 0.0};
    contact_triangle[1].position = {0.5, 0.0};
    contact_triangle[2].position = {0.25, 0.4};
    for (auto& particle : contact_triangle) particle.radius = 0.6;
    if (!pipeline.solve(contact_triangle, contacts) || contacts.size() != 3)
        throw std::runtime_error(
            "Particle pipeline must retain every overlap from the pre-solve configuration");

    // Exact coincident centers use a deterministic fallback normal.
    std::vector<piz::Particle> coincident(2);
    coincident[0].radius = 0.5;
    coincident[1].radius = 0.5;
    if (!pipeline.solve(coincident, contacts) || contacts.size() != 1 ||
        !coincident[0].position.is_finite() || !coincident[1].position.is_finite())
        throw std::runtime_error("Coincident particle centers must be resolved deterministically");

    // Invalid particle state must be rejected and must not leak previous contacts.
    isolated.front().radius = std::numeric_limits<double>::quiet_NaN();
    if (pipeline.solve(isolated, contacts) || !contacts.empty())
        throw std::runtime_error("Invalid particle radius must be rejected without stale contacts");
}
