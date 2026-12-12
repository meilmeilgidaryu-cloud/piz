#pragma once

#include "engine/vector2.hpp"

namespace piz {

struct Particle {
    Vector2 position{};
    Vector2 velocity{};
    Vector2 accumulated_force{};
    double mass{1.0};
    bool is_static{false};

    void apply_force(const Vector2& force) noexcept;
    void clear_forces() noexcept;
    [[nodiscard]] Vector2 acceleration() const noexcept;
    void integrate(double delta_seconds) noexcept;
};

} // namespace piz
