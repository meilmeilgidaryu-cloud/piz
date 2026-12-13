#include "engine/broadphase.hpp"
#include "engine/collision_pipeline.hpp"
#include "engine/gravity_field.hpp"
#include "engine/particle_collision.hpp"
#include "engine/simulation.hpp"
#include "engine/sph_fluid.hpp"
#include "engine/wave_field.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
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

void benchmark_broadphase(std::size_t count, bool dense, double cell_size) {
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
    piz::UniformGridBroadphase2D broadphase(cell_size);
    std::vector<piz::BroadphasePair2D> pairs;
    const double elapsed = measure_milliseconds([&] {
        if (!broadphase.compute_pairs(proxies, pairs)) {
            std::cerr << "Broadphase rejected benchmark input.\n";
            std::exit(2);
        }
    }, 7);
    const auto actual_overlaps = count_actual_overlaps(proxies);
    std::cout << (dense ? "uniform_grid_same_cell," : "uniform_grid_sparse,")
              << count << ',' << std::fixed << std::setprecision(2) << cell_size << ','
              << std::setprecision(4) << elapsed << ',' << pairs.size() << ','
              << actual_overlaps << '\n';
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
    std::cout << "particle_step," << count << ",0.00," << std::fixed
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
    std::cout << "rigid_body_step," << count << ",0.00," << std::fixed
              << std::setprecision(4) << elapsed << ','
              << simulation.collision_contacts().size() << ','
              << simulation.collision_contacts().size() << '\n';
}

std::size_t count_circle_overlaps(const std::vector<piz::Particle>& particles) {
    std::size_t count = 0;
    for (std::size_t i = 0; i < particles.size(); ++i) {
        for (std::size_t j = i + 1; j < particles.size(); ++j) {
            const double dx = particles[j].position.x - particles[i].position.x;
            const double dy = particles[j].position.y - particles[i].position.y;
            if (std::hypot(dx, dy) <
                particles[i].radius + particles[j].radius)
                ++count;
        }
    }
    return count;
}

void benchmark_dense_particle_collisions(std::size_t count) {
    const std::size_t side = static_cast<std::size_t>(
        std::ceil(std::sqrt(static_cast<double>(count))));
    constexpr double radius = 0.30;
    constexpr double spacing = 0.45;

    std::vector<piz::Particle> particles(count);
    std::vector<piz::Vector2> initial_positions;
    initial_positions.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        particles[i].position = {
            static_cast<double>(i % side) * spacing,
            static_cast<double>(i / side) * spacing};
        particles[i].radius = radius;
        initial_positions.push_back(particles[i].position);
    }
    const std::size_t actual_overlaps = count_circle_overlaps(particles);

    piz::ParticleCollisionPipeline2D pipeline(1.0);
    std::vector<piz::ParticleContact2D> contacts;
    std::size_t measured_contacts = 0;
    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            particles[i].position = initial_positions[i];
            particles[i].velocity = {};
            particles[i].radius = radius;
        }
        if (!pipeline.solve(particles, contacts, 0.0, 0.5)) {
            std::cerr << "Dense particle collision benchmark rejected input.\n";
            std::exit(6);
        }
        measured_contacts = contacts.size();
    }, 7);

    if (measured_contacts != actual_overlaps) {
        std::cerr << "Dense particle contact count did not match circle geometry.\n";
        std::exit(7);
    }
    std::cout << "particle_collision_dense_step," << count << ",0.00,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << measured_contacts << ',' << actual_overlaps << '\n';
}

void benchmark_sparse_particle_rigid_collisions(std::size_t count) {
    constexpr double spacing = 1.0;
    constexpr double radius = 0.10;
    std::vector<piz::Particle> particles(count);
    std::vector<piz::Vector2> initial_positions;
    initial_positions.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        particles[i].position = {
            5.0 + static_cast<double>(i % 100) * spacing,
            5.0 + static_cast<double>(i / 100) * spacing};
        particles[i].radius = radius;
        initial_positions.push_back(particles[i].position);
    }

    piz::RigidBody2D static_box;
    static_box.is_static = true;
    const piz::Vector2 half{1.0, 1.0};
    const piz::Aabb2D bounds{static_box.position - half, static_box.position + half};
    const std::vector<piz::CollisionBody2D> shapes{
        {1, bounds, &static_box, half, 0.0}};

    piz::ParticleCollisionPipeline2D pipeline(1.0);
    std::vector<piz::ParticleRigidContact2D> contacts;
    std::size_t measured_contacts = 0;
    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            particles[i].position = initial_positions[i];
            particles[i].velocity = {};
            particles[i].radius = radius;
        }
        if (!pipeline.solve_against_rigid_bodies(particles, shapes, contacts)) {
            std::cerr << "Sparse particle-rigid benchmark rejected input.\n";
            std::exit(11);
        }
        measured_contacts = contacts.size();
    }, 31);
    if (!contacts.empty() || measured_contacts != 0) {
        std::cerr << "Sparse particle-rigid benchmark unexpectedly detected contacts.\n";
        std::exit(12);
    }
    std::cout << "particle_rigid_sparse_step," << count << ",0.00,"
              << std::fixed << std::setprecision(4) << elapsed << ",0,0\n";
}

void benchmark_dense_particle_rigid_collisions(std::size_t count) {
    constexpr double radius = 0.30;
    constexpr double particle_y = 0.75;
    constexpr double spacing = 0.70;
    const piz::Vector2 half_extents{
        static_cast<double>(count) * spacing * 0.5 + 1.0, 0.5};

    piz::RigidBody2D floor;
    floor.is_static = true;
    const piz::Vector2 floor_world_half{half_extents.x, half_extents.y};
    const piz::Aabb2D floor_bounds{
        floor.position - floor_world_half, floor.position + floor_world_half};
    const std::vector<piz::CollisionBody2D> rigid_bodies{
        {1, floor_bounds, &floor, half_extents, 0.0}};

    std::vector<piz::Particle> particles(count);
    std::vector<piz::Vector2> initial_positions;
    initial_positions.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const double x =
            (static_cast<double>(i) - (static_cast<double>(count) - 1.0) * 0.5) *
            spacing;
        particles[i].position = {x, particle_y};
        particles[i].velocity = {0.0, -1.0};
        particles[i].radius = radius;
        initial_positions.push_back(particles[i].position);
    }

    std::size_t actual_overlaps = 0;
    for (const auto& particle : particles) {
        const double dx = std::max(std::abs(particle.position.x) - half_extents.x, 0.0);
        const double dy = std::max(std::abs(particle.position.y) - half_extents.y, 0.0);
        if (std::hypot(dx, dy) < particle.radius) ++actual_overlaps;
    }

    piz::ParticleCollisionPipeline2D pipeline(1.0);
    std::vector<piz::ParticleRigidContact2D> contacts;
    std::size_t measured_contacts = 0;
    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            particles[i].position = initial_positions[i];
            particles[i].velocity = {0.0, -1.0};
            particles[i].radius = radius;
        }
        if (!pipeline.solve_against_rigid_bodies(
                particles, rigid_bodies, contacts, 0.0, 0.5)) {
            std::cerr << "Dense particle-rigid benchmark rejected input.\n";
            std::exit(8);
        }
        measured_contacts = contacts.size();
    }, 7);

    if (measured_contacts != actual_overlaps) {
        std::cerr << "Dense particle-rigid contact count did not match circle/OBB geometry.\n";
        std::exit(9);
    }
    std::cout << "particle_rigid_collision_dense_step," << count << ",0.00,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << measured_contacts << ',' << actual_overlaps << '\n';
}

void benchmark_sph(std::size_t count) {
    piz::SphFluidSettings2D settings;
    settings.smoothing_length = 0.5;
    settings.rest_density = 0.1;
    settings.pressure_stiffness = 1.0;
    settings.viscosity = 0.02;
    settings.gravity = {};

    piz::SphFluid2D fluid(settings);
    const std::size_t side = static_cast<std::size_t>(
        std::ceil(std::sqrt(static_cast<double>(count))));
    std::vector<piz::Vector2> initial_positions;
    initial_positions.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        piz::SphFluidParticle2D particle;
        particle.position = {
            static_cast<double>(i % side) * 0.30,
            static_cast<double>(i / side) * 0.30};
        particle.velocity = {
            (static_cast<double>(i % 3) - 1.0) * 0.01,
            (static_cast<double>(i % 5) - 2.0) * 0.01};
        particle.mass = 0.05;
        fluid.add_particle(particle);
        initial_positions.push_back(particle.position);
    }

    std::size_t actual_neighbor_pairs = 0;
    for (std::size_t i = 0; i < initial_positions.size(); ++i) {
        for (std::size_t j = i + 1; j < initial_positions.size(); ++j) {
            if ((initial_positions[j] - initial_positions[i]).length() <
                settings.smoothing_length)
                ++actual_neighbor_pairs;
        }
    }

    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            auto& particle = fluid.particles()[i];
            particle.position = initial_positions[i];
            particle.velocity = {
                (static_cast<double>(i % 3) - 1.0) * 0.01,
                (static_cast<double>(i % 5) - 2.0) * 0.01};
        }
        if (!fluid.step(0.0005)) {
            std::cerr << "SPH benchmark rejected input.\n";
            std::exit(10);
        }
    }, 7);
    if (fluid.last_neighbor_pair_count() != actual_neighbor_pairs ||
        fluid.last_candidate_pair_count() < actual_neighbor_pairs) {
        std::cerr << "SPH benchmark neighbor count does not match all-pairs geometry.\n";
        std::exit(13);
    }
    std::cout << "sph_step," << count << ",0.00," << std::fixed
              << std::setprecision(4) << elapsed << ','
              << fluid.last_candidate_pair_count() << ','
              << fluid.last_neighbor_pair_count() << '\n';
}

void benchmark_sph_rigid_boundaries(std::size_t count) {
    piz::SphFluidSettings2D settings;
    settings.smoothing_length = 0.5;
    settings.rest_density = 100.0;
    settings.pressure_stiffness = 0.0;
    settings.viscosity = 0.0;
    settings.gravity = {};
    piz::SphFluid2D fluid(settings);

    constexpr double spacing = 0.8;
    const double half_width =
        static_cast<double>(count) * spacing * 0.5 + 1.0;
    piz::RigidBody2D floor;
    floor.is_static = true;
    const piz::Vector2 half{half_width, 0.5};
    const piz::Aabb2D bounds{floor.position - half, floor.position + half};
    const std::vector<piz::CollisionBody2D> shapes{
        {1, bounds, &floor, half, 0.0}};

    std::vector<piz::Vector2> initial_positions;
    initial_positions.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        piz::SphFluidParticle2D particle;
        particle.position = {
            (static_cast<double>(i) - (static_cast<double>(count) - 1.0) * 0.5) *
                spacing,
            0.55};
        particle.mass = 0.05;
        fluid.add_particle(particle);
        initial_positions.push_back(particle.position);
    }

    std::size_t measured_contacts = 0;
    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            fluid.particles()[i].position = initial_positions[i];
            fluid.particles()[i].velocity = {0.0, -1.0};
        }
        if (!fluid.step(0.0001) ||
            !fluid.resolve_rigid_boundaries(shapes, 0.0, 0.0)) {
            std::cerr << "SPH rigid-boundary benchmark rejected input.\n";
            std::exit(13);
        }
        measured_contacts = fluid.boundary_contacts().size();
    }, 7);

    if (measured_contacts != count) {
        std::cerr << "SPH rigid-boundary benchmark contact count mismatch.\n";
        std::exit(14);
    }
    std::cout << "sph_rigid_boundary_step," << count << ",0.00,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << measured_contacts << ',' << count << '\n';
}

void benchmark_gravity_field(std::size_t source_count,
                             std::size_t sample_count) {
    piz::GravityFieldSettings2D settings;
    settings.gravitational_constant = 0.25;
    settings.softening_length = 0.15;
    piz::GravityField2D field(settings);

    for (std::size_t i = 0; i < source_count; ++i) {
        const double angle = 6.283185307179586 *
            static_cast<double>(i) / static_cast<double>(source_count);
        const double radius = 2.0 + static_cast<double>(i % 7) * 0.2;
        const piz::GravitySource2D source{
            {radius * std::cos(angle), radius * std::sin(angle)},
            0.5 + static_cast<double>(i % 5) * 0.25};
        if (!field.add_source(source)) {
            std::cerr << "Gravity benchmark source was rejected.\n";
            std::exit(17);
        }
    }

    std::vector<piz::Vector2> sample_positions;
    sample_positions.reserve(sample_count);
    for (std::size_t i = 0; i < sample_count; ++i) {
        sample_positions.push_back({
            static_cast<double>(i % 101) * 0.07 - 3.5,
            static_cast<double>(i / 101) * 0.07 - 3.5});
    }

    double checksum = 0.0;
    const double elapsed = measure_milliseconds([&] {
        double local_checksum = 0.0;
        for (const auto& position : sample_positions) {
            piz::Vector2 acceleration{};
            if (!field.acceleration_at(position, acceleration)) {
                std::cerr << "Gravity benchmark sample was rejected.\n";
                std::exit(18);
            }
            local_checksum += acceleration.x * 0.61803398875 +
                              acceleration.y * 0.38196601125;
        }
        checksum = local_checksum;
    }, 7);
    if (!std::isfinite(checksum)) {
        std::cerr << "Gravity benchmark checksum is not finite.\n";
        std::exit(19);
    }
    std::cout << "gravity_sample," << source_count << ",0.15,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << sample_count << ',' << std::setprecision(6) << checksum << '\n';
}

void benchmark_wave_field(std::size_t width, std::size_t height,
                          piz::WaveBoundaryMode2D boundary_mode) {
    piz::WaveFieldSettings2D settings;
    settings.width = width;
    settings.height = height;
    settings.cell_spacing = 0.1;
    settings.wave_speed = 1.0;
    settings.damping = 0.05;
    settings.boundary_mode = boundary_mode;
    piz::WaveField2D wave(settings);
    if (!wave.add_impulse(width / 2, height / 2, 1.0)) {
        std::cerr << "Wave benchmark impulse was rejected.\\n";
        std::exit(15);
    }

    const double elapsed = measure_milliseconds([&] {
        if (!wave.step(0.005)) {
            std::cerr << "Wave benchmark step was rejected.\\n";
            std::exit(16);
        }
    }, 31);

    const std::size_t interior_nodes = (width - 2) * (height - 2);
    const std::size_t active_nodes = static_cast<std::size_t>(
        std::count_if(wave.displacements().begin(), wave.displacements().end(),
                      [](double value) { return std::abs(value) > 1e-12; }));
    std::cout << (boundary_mode == piz::WaveBoundaryMode2D::fixed_zero
                      ? "wave_step_fixed," : "wave_step_reflective,")
              << wave.node_count() << ",0.10,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << interior_nodes << ',' << active_nodes << '\\n';
}

void benchmark_dense_collision_pipeline(std::size_t count) {
    const std::size_t side = static_cast<std::size_t>(
        std::ceil(std::sqrt(static_cast<double>(count))));
    const piz::Vector2 half{0.30, 0.30};
    const double spacing = 0.45;

    std::vector<piz::RigidBody2D> rigid_bodies(count);
    std::vector<piz::CollisionBody2D> collision_bodies;
    std::vector<piz::Vector2> initial_positions;
    std::vector<piz::BroadphaseProxy2D> initial_proxies;
    collision_bodies.reserve(count);
    initial_positions.reserve(count);
    initial_proxies.reserve(count);

    for (std::size_t i = 0; i < count; ++i) {
        auto& body = rigid_bodies[i];
        body.position = {static_cast<double>(i % side) * spacing,
                         static_cast<double>(i / side) * spacing};
        body.mass = 1.0;
        body.moment_of_inertia = 1.0;
        const piz::Aabb2D bounds{body.position - half, body.position + half};
        initial_positions.push_back(body.position);
        initial_proxies.push_back({static_cast<std::uint32_t>(i + 1), bounds});
        collision_bodies.push_back({
            static_cast<std::uint32_t>(i + 1), bounds, &body, {}, 0.0});
    }

    piz::CollisionPipeline2D pipeline(0.5);
    std::vector<piz::CollisionContact2D> contacts;
    std::size_t measured_contacts = 0;
    const double elapsed = measure_milliseconds([&] {
        for (std::size_t i = 0; i < count; ++i) {
            auto& body = rigid_bodies[i];
            body.position = initial_positions[i];
            body.velocity = {};
            body.angle_radians = 0.0;
            body.angular_velocity = 0.0;
            collision_bodies[i].bounds = {
                body.position - half, body.position + half};
            collision_bodies[i].angle_radians = 0.0;
        }
        if (!pipeline.step(collision_bodies, contacts, 6, 0.0, 0.5)) {
            std::cerr << "Dense collision pipeline rejected benchmark input.\n";
            std::exit(4);
        }
        measured_contacts = contacts.size();
    }, 7);

    const std::size_t actual_overlaps = count_actual_overlaps(initial_proxies);
    if (measured_contacts != actual_overlaps) {
        std::cerr << "Dense collision benchmark contact count did not match its geometry.\n";
        std::exit(5);
    }
    std::cout << "collision_pipeline_dense_step," << count << ",0.00,"
              << std::fixed << std::setprecision(4) << elapsed << ','
              << measured_contacts << ',' << actual_overlaps << '\n';
}

} // namespace

int main() {
    std::cout << "benchmark,objects,cell_size,median_ms,candidate_pairs,actual_pairs\n";
    for (const std::size_t count : {100U, 1000U, 5000U}) {
        benchmark_broadphase(count, false, 2.0);
        benchmark_particles(count);
    }
    benchmark_particles(10000);
    for (const std::size_t count : {100U, 500U, 1000U})
        benchmark_rigid_bodies(count);
    // Softened point-mass gravity samples scale with source and query counts.
    benchmark_gravity_field(1U, 4096U);
    benchmark_gravity_field(8U, 4096U);
    benchmark_gravity_field(32U, 4096U);
    benchmark_gravity_field(128U, 4096U);
    // Damped 2D wave grids scale by node count on the scalar CPU reference.
    benchmark_wave_field(64U, 48U, piz::WaveBoundaryMode2D::fixed_zero);
    benchmark_wave_field(128U, 96U, piz::WaveBoundaryMode2D::fixed_zero);
    benchmark_wave_field(256U, 192U, piz::WaveBoundaryMode2D::fixed_zero);
    benchmark_wave_field(64U, 48U, piz::WaveBoundaryMode2D::reflective);
    benchmark_wave_field(128U, 96U, piz::WaveBoundaryMode2D::reflective);
    benchmark_wave_field(256U, 192U, piz::WaveBoundaryMode2D::reflective);
    // SPH density/pressure/viscosity workloads share the same compact grid.
    for (const std::size_t count : {100U, 400U, 900U})
        benchmark_sph(count);
    // SPH particles also collide with OBB boundaries in the fixed-step path.
    for (const std::size_t count : {100U, 400U, 900U})
        benchmark_sph_rigid_boundaries(count);
    // Measure increasing dense workloads with real contacts, not merely
    // broadphase false positives. Contact counts are checked against geometry.
    for (const std::size_t count : {100U, 400U, 900U})
        benchmark_dense_collision_pipeline(count);
    // Particle-circle contacts are benchmarked independently from rigid bodies.
    for (const std::size_t count : {100U, 400U, 900U})
        benchmark_dense_particle_collisions(count);
    // Mixed circle/OBB contacts exercise the particle-to-rigid impulse path.
    for (const std::size_t count : {100U, 400U, 900U})
        benchmark_dense_particle_rigid_collisions(count);
    // Contact-free mixed scenes measure the retained O(n) no-contact snapshot path.
    for (const std::size_t count : {100U, 1000U, 5000U})
        benchmark_sparse_particle_rigid_collisions(count);
    // Sweep cell sizes on identical 1,000-proxy geometry to quantify the
    // candidate-count versus grid-entry/sort-cost trade-off.
    for (const double cell_size : {0.10, 0.20, 0.40, 0.80, 2.00})
        benchmark_broadphase(1000U, true, cell_size);
    return 0;
}
