#include "engine/broadphase.hpp"
#include "engine/simulation.hpp"

#include <algorithm>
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
    function();
    std::vector<double> samples;
    samples.reserve(static_cast<std::size_t>(repetitions));
    for (int i = 0; i < repetitions; ++i) {
        const auto start = Clock::now();
        function();
        const auto end = Clock::now();
        samples.push_back(std::chrono::duration<double, std::milli>(end - start).count());
    }
    std::sort(samples.begin(), samples.end());
    return samples[samples.size() / 2];
}

std::size_t count_actual_overlaps(const std::vector<piz::BroadphaseProxy2D>& proxies) {
    std::size_t count = 0;
    for (std::size_t i = 0; i < proxies.size(); ++i) {
        for (std::size_t j = i + 1; j < proxies.size(); ++j) {
            const auto& a = proxies[i].bounds;
            const auto& b = proxies[j].bounds;
            if (a.min.x <= b.max.x && a.max.x >= b.min.x &&
                a.min.y <= b.max.y && a.max.y >= b.min.y)
                ++count;
        }
    }
    return count;
}

void benchmark_broadphase(std::size_t count, bool dense) {
    std::vector<piz::BroadphaseProxy2D> proxies;
    proxies.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        double x{};
        double y{};
        double half{};
        if (dense) {
            // Keep all tiny, mutually separated boxes in one grid cell.
            // This measures candidate false positives, not true O(n^2)
            // physical overlap. The actual-overlap count is measured outside
            // the timed region.
            x = static_cast<double>(i % 32) * 0.05 + 0.01;
            y = static_cast<double>(i / 32) * 0.05 + 0.01;
            half = 0.01;
        } else {
            const double spacing = 1.25;
            x = static_cast<double>(i % 100) * spacing;
            y = static_cast<double>(i / 100) * spacing;
            half = 0.25;
        }
        proxies.push_back({static_cast<std::uint32_t>(i + 1),
                           {{x - half, y - half}, {x + half, y + half}}});
    }
    piz::UniformGridBroadphase2D broadphase(2.0);
    std::vector<piz::BroadphasePair2D> pairs;
    const double elapsed = measure_milliseconds([&] {
        if (!broadphase.compute_pairs(proxies, pairs)) {
            std::cerr << "Broadphase rejected benchmark input.\n";
            std::exit(2);
        }
    }, 7);
    const auto actual_overlaps = count_actual_overlaps(proxies);
    std::cout << (dense ? "uniform_grid_same_cell," : "uniform_grid_sparse,")
              << count << ',' << std::fixed << std::setprecision(4)
              << elapsed << ',' << pairs.size() << ',' << actual_overlaps << '\n';
}

void benchmark_particles(std::size_t count) {
    piz::SimulationSettings settings;
    settings.gravity = {0.0, 0.0};
    piz::Simulation simulation(settings);
    for (std::size_t i = 0; i < count; ++i) {
        piz::Particle particle;
        particle.position = {static_cast<double>(i % 100) * 2.0,
                            static_cast<double>(i / 100) * 2.0 + 100.0};
        simulation.add_particle(particle);
    }
    const double elapsed = measure_milliseconds([&] { simulation.step(); }, 101);
    std::cout << "particle_step," << count << ',' << std::fixed
              << std::setprecision(4) << elapsed << ",0,0\n";
}

void benchmark_rigid_bodies(std::size_t count) {
    piz::SimulationSettings settings;
    settings.gravity = {0.0, 0.0};
    piz::Simulation simulation(settings);
    for (std::size_t i = 0; i < count; ++i) {
        piz::RigidBody2D body;
        body.position = {static_cast<double>(i % 100) * 1.25,
                         static_cast<double>(i / 100) * 1.25 + 100.0};
        simulation.add_rigid_body(body, {0.25, 0.25});
    }
    const double elapsed = measure_milliseconds([&] { simulation.step(); }, 7);
    if (!simulation.last_collision_step_succeeded()) {
        std::cerr << "Rigid-body benchmark simulation reported a collision failure.\n";
        std::exit(3);
    }
    std::cout << "rigid_body_step," << count << ',' << std::fixed
              << std::setprecision(4) << elapsed << ','
              << simulation.collision_contacts().size() << ','
              << simulation.collision_contacts().size() << '\n';
}
} // namespace

int main() {
    std::cout << "benchmark,objects,median_ms,candidate_pairs,actual_overlaps\n";
    for (const std::size_t count : {100U, 1000U, 5000U}) {
        benchmark_broadphase(count, false);
        benchmark_particles(count);
    }
    benchmark_particles(10000);
    for (const std::size_t count : {100U, 500U, 1000U})
        benchmark_rigid_bodies(count);
    for (const std::size_t count : {100U, 500U, 1000U})
        benchmark_broadphase(count, true);
    return 0;
}
