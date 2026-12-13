#pragma once

#include "engine/vector2.hpp"

#include <cstddef>
#include <vector>

namespace piz {

struct GravitySource2D {
    Vector2 position{};
    double mass{1.0};
};

struct GravityFieldSettings2D {
    double gravitational_constant{1.0};
    double softening_length{0.1};
};

// A deterministic CPU reference field for softened inverse-square gravity.
// Source masses are stationary; callers sample acceleration at moving bodies.
class GravityField2D {
public:
    explicit GravityField2D(GravityFieldSettings2D settings = {});

    [[nodiscard]] bool configure(const GravityFieldSettings2D& settings) noexcept;
    [[nodiscard]] bool add_source(const GravitySource2D& source);
    void clear() noexcept;

    [[nodiscard]] bool acceleration_at(const Vector2& position,
                                       Vector2& acceleration) const noexcept;
    [[nodiscard]] const GravityFieldSettings2D& settings() const noexcept {
        return settings_;
    }
    [[nodiscard]] const std::vector<GravitySource2D>& sources() const noexcept {
        return sources_;
    }
    [[nodiscard]] std::size_t source_count() const noexcept {
        return sources_.size();
    }

private:
    GravityFieldSettings2D settings_{};
    std::vector<GravitySource2D> sources_;
};

} // namespace piz
