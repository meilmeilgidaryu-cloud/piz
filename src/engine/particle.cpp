#include "engine/particle.hpp"

namespace piz {

void Particle::apply_force(const Vector2& force) noexcept {
    if (!is_static) accumulated_force += force;
}

void Particle::clear_forces() noexcept {
    accumulated_force = {};
}

Vector2 Particle::acceleration() const noexcept {
    if (is_static || mass <= 0.0) return {};
    return accumulated_force / mass;
}

void Particle::integrate(double delta_seconds) noexcept {
    if (is_static || delta_seconds <= 0.0 || mass <= 0.0) {
        clear_forces();
        return;
    }
    velocity += acceleration() * delta_seconds;
    position += velocity * delta_seconds;
    clear_forces();
}

} // namespace piz
