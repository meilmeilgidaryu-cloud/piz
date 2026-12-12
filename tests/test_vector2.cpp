#include "engine/vector2.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

void test_vector2() {
    const piz::Vector2 a{3.0, 4.0};
    if (std::abs(a.length() - 5.0) > 1e-12) throw std::runtime_error("Vector2 length");
    const auto b = a + piz::Vector2{1.0, -2.0};
    if (b.x != 4.0 || b.y != 2.0) throw std::runtime_error("Vector2 addition");
    if (!a.is_finite()) throw std::runtime_error("Finite vector should be accepted");
    if (piz::Vector2{std::numeric_limits<double>::infinity(), 0.0}.is_finite())
        throw std::runtime_error("Infinite vector should be rejected");
}
