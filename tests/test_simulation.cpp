#include "engine/simulation.hpp"

#include <cmath>
#include <stdexcept>

void test_simulation() {
    piz::Simulation simulation;
    piz::Particle particle;
    particle.position = {0.0, 10.0};
    simulation.add_particle(particle);
    simulation.advance(1.0 / 60.0);

    const auto& result = simulation.particles().front();
    if (!(result.position.y < 10.0)) throw std::runtime_error("Gravity should move particle downward");
    if (std::abs(simulation.simulated_time() - 1.0 / 60.0) > 1e-10)
        throw std::runtime_error("Fixed-step clock should execute two 1/120s steps");

    const auto before = result.position.y;
    simulation.advance(0.0);
    if (simulation.particles().front().position.y != before)
        throw std::runtime_error("Zero frame delta must not advance simulation");
}
