#include "engine/gravity_field.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

void test_gravity_field() {
    piz::GravityFieldSettings2D settings;
    settings.gravitational_constant = 2.0;
    settings.softening_length = 0.1;
    piz::GravityField2D field(settings);

    if (!field.add_source({{0.0, 0.0}, 10.0}))
        throw std::runtime_error("Gravity field must accept a finite positive-mass source");

    piz::Vector2 acceleration{};
    if (!field.acceleration_at({2.0, 0.0}, acceleration))
        throw std::runtime_error("Gravity field must sample finite positions");
    const double distance_squared = 4.0 + 0.01;
    const double expected_x =
        -2.0 * 10.0 * 2.0 /
        (distance_squared * std::sqrt(distance_squared));
    if (std::abs(acceleration.x - expected_x) > 1e-12 ||
        std::abs(acceleration.y) > 1e-12)
        throw std::runtime_error("Softened inverse-square gravity magnitude is incorrect");

    // The source location itself remains finite because of gravitational softening.
    if (!field.acceleration_at({0.0, 0.0}, acceleration) ||
        acceleration.length_squared() != 0.0)
        throw std::runtime_error("Gravity softening must avoid a singular source acceleration");

    // Symmetric sources cancel at the origin.
    piz::GravityField2D symmetric(settings);
    if (!symmetric.add_source({{-1.0, 0.0}, 4.0}) ||
        !symmetric.add_source({{1.0, 0.0}, 4.0}) ||
        !symmetric.acceleration_at({0.0, 0.0}, acceleration) ||
        acceleration.length() > 1e-12)
        throw std::runtime_error("Gravity field must obey vector superposition symmetry");

    // Independent sample points must be deterministic and not mutate the field.
    piz::Vector2 first_sample{};
    piz::Vector2 second_sample{};
    if (!field.acceleration_at({2.0, 1.0}, first_sample) ||
        !field.acceleration_at({2.0, 1.0}, second_sample) ||
        (first_sample - second_sample).length_squared() != 0.0)
        throw std::runtime_error("Gravity sampling must be deterministic");

    // Invalid runtime settings must not replace the prior valid configuration.
    auto invalid_settings = settings;
    invalid_settings.softening_length = 0.0;
    if (field.configure(invalid_settings) ||
        field.settings().softening_length != settings.softening_length)
        throw std::runtime_error("Invalid gravity settings must preserve the existing field");

    if (field.acceleration_at(
            {std::numeric_limits<double>::quiet_NaN(), 0.0}, acceleration))
        throw std::runtime_error("Gravity field must reject non-finite query positions");

    if (field.add_source({{0.0, 0.0}, 0.0}) ||
        field.add_source({{std::numeric_limits<double>::infinity(), 0.0}, 1.0}))
        throw std::runtime_error("Gravity field must reject invalid mass sources");

    field.clear();
    if (field.source_count() != 0 ||
        !field.acceleration_at({4.0, -3.0}, acceleration) ||
        acceleration.length_squared() != 0.0)
        throw std::runtime_error("Cleared gravity field must return zero acceleration");
}
