#include "engine/wave_field.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

void test_wave_field() {
    piz::WaveFieldSettings2D settings;
    settings.width = 33;
    settings.height = 25;
    settings.cell_spacing = 0.1;
    settings.wave_speed = 1.0;
    settings.damping = 0.05;
    piz::WaveField2D wave(settings);

    if (!wave.is_configured() || wave.node_count() != 33U * 25U ||
        wave.has_activity())
        throw std::runtime_error("Wave field must allocate its configured zero state");

    if (!wave.add_impulse(16, 12, 1.0) ||
        std::abs(wave.displacement_at(16, 12) - 1.0) > 1e-12 ||
        wave.displacement_at(15, 12) != 0.0 ||
        !wave.has_activity())
        throw std::runtime_error("Wave impulse must create a localized finite displacement");

    const double old_center = wave.displacement_at(16, 12);
    if (!wave.step(0.01))
        throw std::runtime_error("Stable damped wave step must succeed");
    if (!(wave.displacement_at(16, 12) < old_center) ||
        !(wave.displacement_at(15, 12) > 0.0) ||
        std::abs(wave.displacement_at(15, 12) -
                 wave.displacement_at(17, 12)) > 1e-12 ||
        std::abs(wave.displacement_at(16, 11) -
                 wave.displacement_at(16, 13)) > 1e-12)
        throw std::runtime_error("Wave pulse must propagate symmetrically to adjacent nodes");
    if (wave.displacement_at(0, 12) != 0.0 ||
        wave.displacement_at(32, 12) != 0.0 ||
        wave.displacement_at(16, 0) != 0.0 ||
        wave.displacement_at(16, 24) != 0.0)
        throw std::runtime_error("Wave field must preserve fixed zero boundary conditions");

    for (int step = 0; step < 100; ++step) {
        if (!wave.step(0.01))
            throw std::runtime_error("Repeated stable wave steps must remain finite");
    }
    if (!std::isfinite(wave.maximum_absolute_displacement()) ||
        wave.maximum_absolute_displacement() <= 0.0)
        throw std::runtime_error("Wave amplitude telemetry must remain finite and positive");

    // CFL violations must fail without modifying the active displacement field.
    const double before_unstable_step = wave.displacement_at(16, 12);
    if (wave.step(0.1) ||
        wave.displacement_at(16, 12) != before_unstable_step)
        throw std::runtime_error("Unstable CFL timestep must be rejected transactionally");

    if (wave.add_impulse(0, 12, 1.0) ||
        wave.add_impulse(16, 12, std::numeric_limits<double>::quiet_NaN()))
        throw std::runtime_error("Wave impulses must reject boundary nodes and non-finite amplitudes");

    // Runtime reconfiguration is transactional and clears all old wave state.
    piz::WaveFieldSettings2D invalid = settings;
    invalid.width = 2;
    if (wave.configure(invalid) || wave.settings().width != settings.width ||
        std::abs(wave.displacement_at(16, 12) - before_unstable_step) > 1e-12)
        throw std::runtime_error("Invalid wave configuration must preserve the active field");
    settings.width = 17;
    settings.height = 13;
    if (!wave.configure(settings) || wave.node_count() != 17U * 13U ||
        wave.has_activity() || wave.maximum_absolute_displacement() != 0.0)
        throw std::runtime_error("Valid wave reconfiguration must reset the field state");

    wave.clear();
    if (wave.has_activity() || wave.maximum_absolute_displacement() != 0.0 ||
        wave.displacement_at(8, 6) != 0.0)
        throw std::runtime_error("Wave clear must reset all displacement state");

    // Damping must reduce a comparable wave field's total absolute amplitude.
    auto undamped_settings = settings;
    undamped_settings.damping = 0.0;
    piz::WaveField2D undamped(undamped_settings);
    piz::WaveField2D damped(settings);
    if (!undamped.add_impulse(8, 6, 1.0) ||
        !damped.add_impulse(8, 6, 1.0))
        throw std::runtime_error("Wave damping fixture impulses must succeed");
    for (int step = 0; step < 40; ++step) {
        if (!undamped.step(0.005) || !damped.step(0.005))
            throw std::runtime_error("Wave damping comparison steps must remain stable");
    }
    double undamped_sum = 0.0;
    double damped_sum = 0.0;
    for (std::size_t i = 0; i < undamped.displacements().size(); ++i) {
        undamped_sum += std::abs(undamped.displacements()[i]);
        damped_sum += std::abs(damped.displacements()[i]);
    }
    if (!(damped_sum < undamped_sum))
        throw std::runtime_error("Wave damping must reduce total displacement amplitude");

    // Reflective Neumann edges copy the nearest interior value once a
    // pulse reaches the boundary, unlike the default fixed-zero mode.
    auto reflective_settings = settings;
    reflective_settings.width = 9;
    reflective_settings.height = 9;
    reflective_settings.cell_spacing = 0.1;
    reflective_settings.wave_speed = 1.0;
    reflective_settings.damping = 0.0;
    reflective_settings.boundary_mode = piz::WaveBoundaryMode2D::reflective;
    piz::WaveField2D reflective(reflective_settings);
    if (!reflective.add_impulse(4, 4, 1.0))
        throw std::runtime_error("Reflective wave fixture impulse must succeed");
    for (int step = 0; step < 90; ++step) {
        if (!reflective.step(0.01))
            throw std::runtime_error("Reflective wave steps must remain CFL-stable");
    }
    double reflective_edge_maximum = 0.0;
    for (std::size_t x = 0; x < reflective_settings.width; ++x) {
        reflective_edge_maximum = std::max(
            reflective_edge_maximum, std::abs(reflective.displacement_at(x, 0)));
        reflective_edge_maximum = std::max(
            reflective_edge_maximum,
            std::abs(reflective.displacement_at(x, reflective_settings.height - 1)));
    }
    for (std::size_t y = 0; y < reflective_settings.height; ++y) {
        reflective_edge_maximum = std::max(
            reflective_edge_maximum, std::abs(reflective.displacement_at(0, y)));
        reflective_edge_maximum = std::max(
            reflective_edge_maximum,
            std::abs(reflective.displacement_at(reflective_settings.width - 1, y)));
    }
    if (!(reflective_edge_maximum > 1e-8))
        throw std::runtime_error("Reflective wave boundaries must return a non-zero pulse to the edge");

    // Switching boundary modes must preserve the current wave time level;
    // the selected mode is applied by the following step, not by reallocation.
    const auto wave_state_before_boundary_switch = reflective.displacements();
    if (!reflective.has_activity() ||
        !reflective.set_boundary_mode(piz::WaveBoundaryMode2D::fixed_zero) ||
        reflective.settings().boundary_mode != piz::WaveBoundaryMode2D::fixed_zero ||
        reflective.displacements() != wave_state_before_boundary_switch)
        throw std::runtime_error(
            "Changing wave boundary mode must preserve the active displacement state");
    if (!reflective.step(0.01))
        throw std::runtime_error("Wave field must step after changing boundary mode");
    for (std::size_t x = 0; x < reflective_settings.width; ++x) {
        if (reflective.displacement_at(x, 0) != 0.0 ||
            reflective.displacement_at(x, reflective_settings.height - 1) != 0.0)
            throw std::runtime_error(
                "Fixed-zero boundary mode must take effect on the next step");
    }

    // Unknown boundary enums are rejected without mutating the configured field.
    auto invalid_boundary_settings = reflective_settings;
    invalid_boundary_settings.boundary_mode =
        static_cast<piz::WaveBoundaryMode2D>(255);
    if (reflective.configure(invalid_boundary_settings) ||
        reflective.settings().boundary_mode != piz::WaveBoundaryMode2D::fixed_zero ||
        reflective.set_boundary_mode(static_cast<piz::WaveBoundaryMode2D>(255)) ||
        reflective.settings().boundary_mode != piz::WaveBoundaryMode2D::fixed_zero)
        throw std::runtime_error("Wave field must reject unsupported boundary modes transactionally");

    piz::WaveField2D disabled;
    if (!disabled.step(0.01) || disabled.is_configured() ||
        disabled.add_impulse(1, 1, 1.0))
        throw std::runtime_error("Default wave field must remain safely disabled until configured");
}
