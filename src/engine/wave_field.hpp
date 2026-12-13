#pragma once

#include <cstddef>
#include <vector>

namespace piz {

enum class WaveBoundaryMode2D {
    fixed_zero,
    reflective
};

struct WaveFieldSettings2D {
    std::size_t width{0};
    std::size_t height{0};
    double cell_spacing{0.1};
    double wave_speed{1.0};
    double damping{0.05};
    WaveBoundaryMode2D boundary_mode{WaveBoundaryMode2D::fixed_zero};
};

// CPU reference solver for the damped 2D scalar wave equation using a
// second-order finite-difference time integrator and selectable edge conditions.
class WaveField2D {
public:
    WaveField2D() = default;
    explicit WaveField2D(WaveFieldSettings2D settings);

    [[nodiscard]] bool configure(const WaveFieldSettings2D& settings);
    [[nodiscard]] bool set_boundary_mode(WaveBoundaryMode2D mode) noexcept;
    [[nodiscard]] bool add_impulse(std::size_t x, std::size_t y,
                                   double amplitude);
    [[nodiscard]] bool step(double delta_seconds);
    void clear() noexcept;

    [[nodiscard]] bool is_configured() const noexcept {
        return settings_.width >= 3 && settings_.height >= 3;
    }
    [[nodiscard]] bool has_activity() const noexcept { return active_; }
    [[nodiscard]] const WaveFieldSettings2D& settings() const noexcept {
        return settings_;
    }
    [[nodiscard]] const std::vector<double>& displacements() const noexcept {
        return current_;
    }
    [[nodiscard]] double displacement_at(std::size_t x,
                                         std::size_t y) const noexcept;
    [[nodiscard]] double maximum_absolute_displacement() const noexcept {
        return maximum_absolute_displacement_;
    }
    [[nodiscard]] std::size_t node_count() const noexcept {
        return current_.size();
    }

private:
    WaveFieldSettings2D settings_{};
    std::vector<double> current_;
    std::vector<double> previous_;
    std::vector<double> next_;
    bool active_{false};
    double maximum_absolute_displacement_{0.0};
};

} // namespace piz
