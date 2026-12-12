#include "engine/broadphase.hpp"
#include "engine/simulation.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;

template <typename Function>
double measure_milliseconds(Function&& function, int repetitions) {
    const auto start = Clock::now();
    for (int i = 0; i < repetitions; ++i) function();
    const auto end = Clock::now();
    return std::chrono::duration<double, std::milli>(end - start).count() /
           static_cast<double>(repetitions);
}

void benchmark_broadphase(std::size_t count) {
    std::vector<piz::BroadphaseProxy2D> proxies;
    proxies.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const double x = static_cast<double>(i % 100) * 1.25;
        const double y = static_cast<double>(i / 100) * 1.25;
        proxies.push_back({static_cast<std::uint32_t>(i + 1),
                           {{x, y}, {x + 0.5, y + 0.5}}});
    }
    piz::UniformGridBroadphase2D broadphase(2.0);
    std::vector<piz::BroadphasePair2D> pairs;
    const double elapsed = measure_milliseconds([&] {
        if (!broadphase.compute_pairs(proxies, pairs)) {
            std::cerr << "Broadphase rejected benchmark input.\n";
            std::exit(2);
        }
    }, 5);
    std::cout << "uniform_grid," << count << ',' << std::fixed
              << std::setprecision(4) << elapsed << ',' << pairs.size() << '\n';
}

void benchmark_simulation(std::size_t count) {
    piz::Simulation simulation;
    for (std::size_t i = 0; i < count; ++i) {
        piz::Particle particle;
        particle.position = {static_cast<double>(i % 100) * 2.0,
                            static_cast<double>(i / 100) * 2.0 + 100.0};
        simulation.add_particle(particle);
    }
    const double elapsed = measure_milliseconds([&] { simulation.step(); }, 100);
    std::cout << "particle_step," << count << ',' << std::fixed
              << std::setprecision(4) << elapsed << ",0\n";
}
} // namespace

int main() {
    std::cout << "benchmark,objects,mean_ms,output_count\n";
    for (const std::size_t count : {100U, 1000U, 5000U}) {
        benchmark_broadphase(count);
        benchmark_simulation(count);
    }
    return 0;
}
