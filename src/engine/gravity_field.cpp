#include "engine/gravity_field.hpp"

#include <cmath>
#include <stdexcept>

namespace piz {
namespace {

constexpr std::size_t kMaximumGravitySources = 4096;

[[nodiscard]] bool valid_settings(const GravityFieldSettings2D& settings) noexcept {
    if (!std::isfinite(settings.gravitational_constant) ||
        settings.gravitational_constant < 0.0 ||
        !std::isfinite(settings.softening_length) ||
        settings.softening_length <= 0.0)
        return false;
    const double softening_squared =
        settings.softening_length * settings.softening_length;
    return std::isfinite(softening_squared) && softening_squared > 0.0;
}

} // namespace

GravityField2D::GravityField2D(GravityFieldSettings2D settings) {
    if (!configure(settings))
        throw std::invalid_argument(
            "Gravity field constant and softening length must be finite and valid");
}

bool GravityField2D::configure(const GravityFieldSettings2D& settings) noexcept {
    if (!valid_settings(settings)) return false;
    settings_ = settings;
    return true;
}

bool GravityField2D::add_source(const GravitySource2D& source) {
    if (!source.position.is_finite() ||
        !std::isfinite(source.mass) || source.mass <= 0.0 ||
        sources_.size() >= kMaximumGravitySources)
        return false;
    sources_.push_back(source);
    return true;
}

void GravityField2D::clear() noexcept {
    sources_.clear();
}

bool GravityField2D::acceleration_at(const Vector2& position,
                                     Vector2& acceleration) const noexcept {
    acceleration = {};
    if (!position.is_finite() || !valid_settings(settings_)) return false;

    const double softening_squared =
        settings_.softening_length * settings_.softening_length;
    Vector2 accumulated{};
    for (const auto& source : sources_) {
        if (!source.position.is_finite() ||
            !std::isfinite(source.mass) || source.mass <= 0.0)
            return false;

        const Vector2 displacement = source.position - position;
        const double distance_squared =
            displacement.length_squared() + softening_squared;
        if (!std::isfinite(distance_squared) || distance_squared <= 0.0)
            return false;
        const double inverse_distance = 1.0 / std::sqrt(distance_squared);
        const double scale = settings_.gravitational_constant * source.mass *
            inverse_distance * inverse_distance * inverse_distance;
        if (!std::isfinite(scale)) return false;
        accumulated += displacement * scale;
        if (!accumulated.is_finite()) return false;
    }

    acceleration = accumulated;
    return true;
}

} // namespace piz
