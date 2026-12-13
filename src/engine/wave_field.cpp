#include "engine/wave_field.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

namespace piz {
namespace {

constexpr std::size_t kMaximumWaveNodes = 1'048'576;
constexpr double kMaximumCourantSquared = 0.5;
constexpr double kActivityThreshold = 1e-14;

[[nodiscard]] bool valid_settings(const WaveFieldSettings2D& settings) noexcept {
    if (settings.width < 3 || settings.height < 3 ||
        settings.width > kMaximumWaveNodes / settings.height ||
        !std::isfinite(settings.cell_spacing) || settings.cell_spacing <= 0.0 ||
        !std::isfinite(settings.wave_speed) || settings.wave_speed <= 0.0 ||
        !std::isfinite(settings.damping) || settings.damping < 0.0 ||
        (settings.boundary_mode != WaveBoundaryMode2D::fixed_zero &&
         settings.boundary_mode != WaveBoundaryMode2D::reflective))
        return false;

    const double spacing_squared = settings.cell_spacing * settings.cell_spacing;
    const double speed_squared = settings.wave_speed * settings.wave_speed;
    return std::isfinite(spacing_squared) && spacing_squared > 0.0 &&
           std::isfinite(speed_squared) && speed_squared > 0.0;
}

} // namespace

WaveField2D::WaveField2D(WaveFieldSettings2D settings) {
    if (!configure(settings))
        throw std::invalid_argument("Wave field settings must be valid and within the node budget");
}

bool WaveField2D::configure(const WaveFieldSettings2D& settings) {
    if (!valid_settings(settings)) return false;
    const std::size_t count = settings.width * settings.height;

    // Allocate all three state buffers before changing the active configuration.
    // If allocation fails, the previous field remains fully usable.
    try {
        std::vector<double> current(count, 0.0);
        std::vector<double> previous(count, 0.0);
        std::vector<double> next(count, 0.0);
        current_.swap(current);
        previous_.swap(previous);
        next_.swap(next);
    } catch (const std::bad_alloc&) {
        return false;
    } catch (const std::length_error&) {
        return false;
    }

    settings_ = settings;
    active_ = false;
    maximum_absolute_displacement_ = 0.0;
    return true;
}

bool WaveField2D::set_boundary_mode(WaveBoundaryMode2D mode) noexcept {
    if (mode != WaveBoundaryMode2D::fixed_zero &&
        mode != WaveBoundaryMode2D::reflective)
        return false;
    settings_.boundary_mode = mode;
    return true;
}

bool WaveField2D::add_impulse(std::size_t x, std::size_t y,
                              double amplitude) {
    if (!is_configured() || x == 0 || y == 0 ||
        x + 1 >= settings_.width || y + 1 >= settings_.height ||
        !std::isfinite(amplitude))
        return false;

    const std::size_t index = y * settings_.width + x;
    const double current_value = current_[index] + amplitude;
    const double previous_value = previous_[index] + amplitude;
    if (!std::isfinite(current_value) || !std::isfinite(previous_value))
        return false;

    current_[index] = current_value;
    previous_[index] = previous_value;
    maximum_absolute_displacement_ =
        std::max(maximum_absolute_displacement_, std::abs(current_value));
    if (amplitude != 0.0) active_ = true;
    return true;
}

bool WaveField2D::step(double delta_seconds) {
    if (!std::isfinite(delta_seconds) || delta_seconds <= 0.0)
        return false;
    if (!is_configured()) return true;
    if (!active_) return true;

    const double travel = settings_.wave_speed * delta_seconds;
    const double courant = travel / settings_.cell_spacing;
    const double courant_squared = courant * courant;
    const double damping_half = 0.5 * settings_.damping * delta_seconds;
    const double denominator = 1.0 + damping_half;
    if (!std::isfinite(courant_squared) ||
        courant_squared > kMaximumCourantSquared ||
        !std::isfinite(damping_half) ||
        !std::isfinite(denominator) || denominator <= 0.0)
        return false;

    std::fill(next_.begin(), next_.end(), 0.0);
    double maximum = 0.0;
    const std::size_t width = settings_.width;
    const std::size_t height = settings_.height;

    for (std::size_t y = 1; y + 1 < height; ++y) {
        const std::size_t row = y * width;
        for (std::size_t x = 1; x + 1 < width; ++x) {
            const std::size_t index = row + x;
            const double center = current_[index];
            const double laplacian_numerator =
                current_[index - 1] + current_[index + 1] +
                current_[index - width] + current_[index + width] -
                4.0 * center;
            const double value =
                (2.0 * center - (1.0 - damping_half) * previous_[index] +
                 courant_squared * laplacian_numerator) / denominator;
            if (!std::isfinite(value)) return false;
            next_[index] = value;
            maximum = std::max(maximum, std::abs(value));
        }
    }

    if (settings_.boundary_mode == WaveBoundaryMode2D::reflective) {
        // Zero-normal-gradient (Neumann) boundaries mirror the nearest
        // interior displacement. This reflects energy rather than pinning
        // the edge to zero as the default Dirichlet mode does.
        for (std::size_t y = 1; y + 1 < height; ++y) {
            const std::size_t row = y * width;
            next_[row] = next_[row + 1];
            next_[row + width - 1] = next_[row + width - 2];
        }
        for (std::size_t x = 0; x < width; ++x) {
            next_[x] = next_[width + x];
            next_[(height - 1) * width + x] =
                next_[(height - 2) * width + x];
        }
        for (const double value : next_) {
            if (!std::isfinite(value)) return false;
            maximum = std::max(maximum, std::abs(value));
        }
    }

    // Commit the new time level only after every node is finite.
    previous_.swap(current_);
    current_.swap(next_);
    maximum_absolute_displacement_ = maximum;
    if (maximum < kActivityThreshold) {
        clear();
    } else {
        active_ = true;
    }
    return true;
}

void WaveField2D::clear() noexcept {
    std::fill(current_.begin(), current_.end(), 0.0);
    std::fill(previous_.begin(), previous_.end(), 0.0);
    std::fill(next_.begin(), next_.end(), 0.0);
    active_ = false;
    maximum_absolute_displacement_ = 0.0;
}

double WaveField2D::displacement_at(std::size_t x,
                                    std::size_t y) const noexcept {
    if (!is_configured() || x >= settings_.width || y >= settings_.height)
        return 0.0;
    return current_[y * settings_.width + x];
}

} // namespace piz
