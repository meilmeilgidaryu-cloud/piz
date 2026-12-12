#pragma once

#include "engine/particle.hpp"

#include <cstddef>
#include <vector>

namespace piz {

struct SimulationSettings {
    double fixed_time_step{1.0 / 120.0};
    Vector2 gravity{0.0, -9.80665};
    std::size_t max_substeps{16};
};

class Simulation {
public:
    explicit Simulation(SimulationSettings settings = {});

    Particle& add_particle(const Particle& particle = {});
    void clear() noexcept;
    void advance(double frame_delta_seconds);
    void step();

    [[nodiscard]] const std::vector<Particle>& particles() const noexcept { return particles_; }
    [[nodiscard]] const SimulationSettings& settings() const noexcept { return settings_; }
    [[nodiscard]] double simulated_time() const noexcept { return simulated_time_; }
    [[nodiscard]] double dropped_time_seconds() const noexcept { return dropped_time_seconds_; }
    [[nodiscard]] std::size_t total_steps() const noexcept { return total_steps_; }
    [[nodiscard]] double interpolation_alpha() const noexcept;

private:
    SimulationSettings settings_;
    std::vector<Particle> particles_;
    double accumulator_{0.0};
    double simulated_time_{0.0};
    double dropped_time_seconds_{0.0};
    std::size_t total_steps_{0};
};

} // namespace piz
