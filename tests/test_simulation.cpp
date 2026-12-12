#include "engine/simulation.hpp"

#include <cmath>
#include <limits>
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
    if (simulation.total_steps() != 2) throw std::runtime_error("Step counter should track executed steps");

    const auto before = result.position.y;
    simulation.advance(0.0);
    simulation.advance(std::numeric_limits<double>::quiet_NaN());
    simulation.advance(std::numeric_limits<double>::infinity());
    if (simulation.particles().front().position.y != before)
        throw std::runtime_error("Invalid frame deltas must not advance simulation");

    piz::Simulation bounded;
    bounded.advance(1.0);
    if (bounded.total_steps() != bounded.settings().max_substeps)
        throw std::runtime_error("Frame advance must respect the substep budget");
    if (!(bounded.dropped_time_seconds() > 0.0))
        throw std::runtime_error("Excess frame time must be accounted as dropped time");
    if (!(bounded.interpolation_alpha() >= 0.0 && bounded.interpolation_alpha() < 1.0))
        throw std::runtime_error("Interpolation alpha must remain in [0, 1)");

    bool rejected = false;
    try {
        auto invalid = bounded.settings();
        invalid.fixed_time_step = std::numeric_limits<double>::quiet_NaN();
        piz::Simulation invalid_simulation(invalid);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    if (!rejected) throw std::runtime_error("Non-finite fixed timestep must be rejected");

    simulation.clear();
    if (simulation.total_steps() != 0 || simulation.dropped_time_seconds() != 0.0 ||
        simulation.simulated_time() != 0.0 || !simulation.particles().empty())
        throw std::runtime_error("Clear must reset simulation state and statistics");
}
