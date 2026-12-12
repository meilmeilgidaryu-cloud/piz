#pragma once

#include <cmath>

namespace piz {

struct Vector2 {
    double x{0.0};
    double y{0.0};

    [[nodiscard]] constexpr Vector2 operator+(const Vector2& rhs) const noexcept {
        return {x + rhs.x, y + rhs.y};
    }
    [[nodiscard]] constexpr Vector2 operator-(const Vector2& rhs) const noexcept {
        return {x - rhs.x, y - rhs.y};
    }
    [[nodiscard]] constexpr Vector2 operator*(double scalar) const noexcept {
        return {x * scalar, y * scalar};
    }
    [[nodiscard]] constexpr Vector2 operator/(double scalar) const noexcept {
        return {x / scalar, y / scalar};
    }
    constexpr Vector2& operator+=(const Vector2& rhs) noexcept {
        x += rhs.x; y += rhs.y; return *this;
    }
    [[nodiscard]] double length() const noexcept { return std::sqrt(x * x + y * y); }
    [[nodiscard]] constexpr double length_squared() const noexcept { return x * x + y * y; }
    [[nodiscard]] bool is_finite() const noexcept {
        return std::isfinite(x) && std::isfinite(y);
    }
};

[[nodiscard]] constexpr Vector2 operator*(double scalar, const Vector2& value) noexcept {
    return value * scalar;
}

} // namespace piz
