#include "engine/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace piz {

Simulation::Simulation(SimulationSettings settings) : settings_(settings) {
    if (!std::isfinite(settings_.fixed_time_step) || settings_.fixed_time_step <= 0.0)
        throw std::invalid_argument("fixed_time_step must be finite and greater than zero");
    if (!settings_.gravity.is_finite())
        throw std::invalid_argument("gravity must contain finite values");
    if (settings_.max_substeps == 0)
        throw std::invalid_argument("max_substeps must be greater than zero");
}

Particle& Simulation::add_particle(const Particle& particle) {
    particles_.push_back(particle);
    return particles_.back();
}

void Simulation::clear() noexcept {
    particles_.clear();
    accumulator_ = 0.0;
    simulated_time_ = 0.0;
    dropped_time_seconds_ = 0.0;
    total_steps_ = 0;
}

void Simulation::advance(double frame_delta_seconds) {
    if (!std::isfinite(frame_delta_seconds) || frame_delta_seconds <= 0.0) return;

    const double max_frame_delta = settings_.fixed_time_step *
        static_cast<double>(settings_.max_substeps);
    const double accepted_delta = std::min(frame_delta_seconds, max_frame_delta);
    dropped_time_seconds_ += frame_delta_seconds - accepted_delta;
    accumulator_ += accepted_delta;

    std::size_t substeps = 0;
    while (accumulator_ >= settings_.fixed_time_step &&
           substeps < settings_.max_substeps) {
        step();
        accumulator_ -= settings_.fixed_time_step;
        ++substeps;
    }
}

void Simulation::step() {
    for (auto& particle : particles_) {
        if (!particle.is_static)
            particle.apply_force(settings_.gravity * particle.mass);
        particle.integrate(settings_.fixed_time_step);
    }
    simulated_time_ += settings_.fixed_time_step;
    ++total_steps_;
}

double Simulation::interpolation_alpha() const noexcept {
    return accumulator_ / settings_.fixed_time_step;
}

} // namespace piz
