#include "engine/particle.hpp"

#include <cmath>

namespace piz {

void Particle::apply_force(const Vector2& force) noexcept {
    if (!is_static && force.is_finite()) accumulated_force += force;
}

void Particle::clear_forces() noexcept {
    accumulated_force = {};
}

Vector2 Particle::acceleration() const noexcept {
    if (is_static || !std::isfinite(mass) || mass <= 0.0 ||
        !accumulated_force.is_finite()) return {};
    return accumulated_force / mass;
}

void Particle::integrate(double delta_seconds) noexcept {
    if (is_static || !std::isfinite(delta_seconds) || delta_seconds <= 0.0 ||
        !std::isfinite(mass) || mass <= 0.0 || !velocity.is_finite() ||
        !position.is_finite() || !accumulated_force.is_finite()) {
        clear_forces();
        return;
    }
    velocity += acceleration() * delta_seconds;
    position += velocity * delta_seconds;
    clear_forces();
}

} // namespace piz
