#pragma once

#include "engine/collision.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace piz {

struct BroadphaseProxy2D {
    std::uint32_t id{0};
    Aabb2D bounds{};
};

using BroadphasePair2D = std::pair<std::uint32_t, std::uint32_t>;

class UniformGridBroadphase2D {
public:
    explicit UniformGridBroadphase2D(double cell_size = 2.0,
                                     std::size_t max_cells_per_proxy = 4096) noexcept
        : cell_size_(cell_size), max_cells_per_proxy_(max_cells_per_proxy) {}

    [[nodiscard]] bool is_configured() const noexcept {
        return std::isfinite(cell_size_) && cell_size_ > 0.0 &&
               max_cells_per_proxy_ > 0;
    }

    // Returns false for invalid configuration, invalid bounds, or duplicate IDs.
    // Proxies spanning too many cells (or outside the safe integer grid range)
    // use a conservative all-proxy fallback, so candidate pairs are never lost.
    [[nodiscard]] bool compute_pairs(
        const std::vector<BroadphaseProxy2D>& proxies,
        std::vector<BroadphasePair2D>& pairs) const {
        pairs.clear();
        if (!is_configured()) return false;

        std::set<std::uint32_t> ids;
        for (const auto& proxy : proxies) {
            if (!is_valid(proxy.bounds) || !ids.insert(proxy.id).second)
                return false;
        }

        using Cell = std::pair<std::int64_t, std::int64_t>;
        std::map<Cell, std::vector<std::uint32_t>> cells;
        std::vector<std::uint32_t> overflow;
        constexpr auto low = std::numeric_limits<std::int64_t>::min() + 1;
        constexpr auto high = std::numeric_limits<std::int64_t>::max() - 1;

        for (const auto& proxy : proxies) {
            std::int64_t min_x{}, min_y{}, max_x{}, max_y{};
            if (!to_cell(proxy.bounds.min.x, min_x) ||
                !to_cell(proxy.bounds.min.y, min_y) ||
                !to_cell(proxy.bounds.max.x, max_x) ||
                !to_cell(proxy.bounds.max.y, max_y) ||
                min_x < low || min_y < low || max_x > high || max_y > high ||
                min_x > max_x || min_y > max_y) {
                overflow.push_back(proxy.id);
                continue;
            }

            const long double width =
                static_cast<long double>(max_x) - static_cast<long double>(min_x) + 1.0L;
            const long double height =
                static_cast<long double>(max_y) - static_cast<long double>(min_y) + 1.0L;
            if (width * height > static_cast<long double>(max_cells_per_proxy_)) {
                overflow.push_back(proxy.id);
                continue;
            }

            for (auto x = min_x;; ++x) {
                for (auto y = min_y;; ++y) {
                    cells[{x, y}].push_back(proxy.id);
                    if (y == max_y) break;
                }
                if (x == max_x) break;
            }
        }

        std::set<BroadphasePair2D> unique;
        const auto add_pair = [&unique](std::uint32_t a, std::uint32_t b) {
            if (a == b) return;
            if (a > b) std::swap(a, b);
            unique.emplace(a, b);
        };

        for (const auto& entry : cells) {
            const auto& occupants = entry.second;
            for (std::size_t i = 0; i < occupants.size(); ++i)
                for (std::size_t j = i + 1; j < occupants.size(); ++j)
                    add_pair(occupants[i], occupants[j]);
        }

        // Conservative fallback: large/out-of-range proxies are paired with
        // every other proxy. False positives are acceptable; missed contacts are not.
        for (const auto id : overflow)
            for (const auto& proxy : proxies)
                add_pair(id, proxy.id);

        pairs.assign(unique.begin(), unique.end());
        return true;
    }

private:
    [[nodiscard]] bool to_cell(double coordinate, std::int64_t& result) const noexcept {
        const long double scaled = std::floor(
            static_cast<long double>(coordinate) / static_cast<long double>(cell_size_));
        const long double min_safe =
            static_cast<long double>(std::numeric_limits<std::int64_t>::min() + 1);
        const long double max_safe =
            static_cast<long double>(std::numeric_limits<std::int64_t>::max() - 1);
        if (!std::isfinite(scaled) || scaled < min_safe || scaled > max_safe)
            return false;
        result = static_cast<std::int64_t>(scaled);
        return true;
    }

    double cell_size_;
    std::size_t max_cells_per_proxy_;
};

} // namespace piz
