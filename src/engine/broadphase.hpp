#pragma once
#include "engine/collision.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace piz {
struct BroadphaseProxy2D { std::uint32_t id{0}; Aabb2D bounds{}; };
using BroadphasePair2D = std::pair<std::uint32_t, std::uint32_t>;

struct BroadphaseCellEntry2D {
    std::int64_t x{0};
    std::int64_t y{0};
    std::int64_t min_x{0};
    std::int64_t min_y{0};
    std::size_t proxy_index{0};
};

// Caller-owned storage keeps the broadphase reentrant while allowing hot
// simulation paths to retain allocations across repeated collision events.
struct BroadphaseWorkspace2D {
    std::vector<std::uint32_t> ids;
    std::vector<BroadphaseCellEntry2D> entries;
    std::vector<std::size_t> overflow;
};

class UniformGridBroadphase2D {
public:
    explicit UniformGridBroadphase2D(double cell_size = 2.0,
                                     std::size_t max_cells_per_proxy = 4096) noexcept
        : cell_size_(cell_size), max_cells_per_proxy_(max_cells_per_proxy) {}
    [[nodiscard]] bool is_configured() const noexcept {
        return std::isfinite(cell_size_) && cell_size_ > 0.0 && max_cells_per_proxy_ > 0;
    }

    // Flat contiguous records avoid per-cell tree allocations. Sorting keeps
    // candidate generation deterministic and portable on the CPU-only path.
    [[nodiscard]] bool compute_pairs(const std::vector<BroadphaseProxy2D>& proxies,
                                     std::vector<BroadphasePair2D>& pairs) const {
        BroadphaseWorkspace2D workspace;
        return compute_pairs(proxies, pairs, workspace);
    }

    [[nodiscard]] bool compute_pairs(const std::vector<BroadphaseProxy2D>& proxies,
                                     std::vector<BroadphasePair2D>& pairs,
                                     BroadphaseWorkspace2D& workspace) const {
        pairs.clear();
        if (!is_configured()) return false;
        auto& ids = workspace.ids;
        ids.clear();
        ids.reserve(proxies.size());
        for (const auto& proxy : proxies) {
            if (!is_valid(proxy.bounds)) return false;
            ids.push_back(proxy.id);
        }
        std::sort(ids.begin(), ids.end());
        if (std::adjacent_find(ids.begin(), ids.end()) != ids.end()) return false;

        auto& entries = workspace.entries;
        entries.clear();
        entries.reserve(proxies.size());
        auto& overflow = workspace.overflow;
        overflow.clear();
        constexpr auto low = std::numeric_limits<std::int64_t>::min() + 1;
        constexpr auto high = std::numeric_limits<std::int64_t>::max() - 1;
        for (std::size_t proxy_index = 0; proxy_index < proxies.size(); ++proxy_index) {
            const auto& proxy = proxies[proxy_index];
            std::int64_t min_x{}, min_y{}, max_x{}, max_y{};
            if (!to_cell(proxy.bounds.min.x, min_x) || !to_cell(proxy.bounds.min.y, min_y) ||
                !to_cell(proxy.bounds.max.x, max_x) || !to_cell(proxy.bounds.max.y, max_y) ||
                min_x < low || min_y < low || max_x > high || max_y > high ||
                min_x > max_x || min_y > max_y) {
                overflow.push_back(proxy_index);
                continue;
            }
            const long double width = static_cast<long double>(max_x) -
                                      static_cast<long double>(min_x) + 1.0L;
            const long double height = static_cast<long double>(max_y) -
                                       static_cast<long double>(min_y) + 1.0L;
            const long double cell_count = width * height;
            if (!std::isfinite(cell_count) ||
                cell_count > static_cast<long double>(max_cells_per_proxy_)) {
                overflow.push_back(proxy_index);
                continue;
            }
            for (auto x = min_x;; ++x) {
                for (auto y = min_y;; ++y) {
                    entries.push_back({x, y, min_x, min_y,
                                       proxy_index});
                    if (y == max_y) break;
                }
                if (x == max_x) break;
            }
        }
        std::sort(entries.begin(), entries.end(), [&proxies](const BroadphaseCellEntry2D& a, const BroadphaseCellEntry2D& b) {
            if (a.x != b.x) return a.x < b.x;
            if (a.y != b.y) return a.y < b.y;
            return proxies[a.proxy_index].id < proxies[b.proxy_index].id;
        });
        const auto add_pair = [&pairs](std::uint32_t a, const Aabb2D& bounds_a,
                                       std::uint32_t b, const Aabb2D& bounds_b) {
            if (a == b || bounds_a.min.x > bounds_b.max.x ||
                bounds_a.max.x < bounds_b.min.x ||
                bounds_a.min.y > bounds_b.max.y ||
                bounds_a.max.y < bounds_b.min.y) return;
            if (a > b) std::swap(a, b);
            pairs.emplace_back(a, b);
        };
        std::size_t begin = 0;
        while (begin < entries.size()) {
            std::size_t end = begin + 1;
            while (end < entries.size() && entries[end].x == entries[begin].x &&
                   entries[end].y == entries[begin].y) ++end;
            // A pair sharing several cells is emitted only in its first
            // common cell (the component-wise maximum of its minimum cells).
            // This avoids a large duplicate-pair allocation in dense scenes.
            for (std::size_t i = begin; i < end; ++i) {
                for (std::size_t j = i + 1; j < end; ++j) {
                    const auto first_common_x =
                        std::max(entries[i].min_x, entries[j].min_x);
                    const auto first_common_y =
                        std::max(entries[i].min_y, entries[j].min_y);
                    if (entries[begin].x == first_common_x &&
                        entries[begin].y == first_common_y)
                        add_pair(proxies[entries[i].proxy_index].id,
                                 proxies[entries[i].proxy_index].bounds,
                                 proxies[entries[j].proxy_index].id,
                                 proxies[entries[j].proxy_index].bounds);
                }
            }
            begin = end;
        }
        // Oversized proxies bypass the grid but still use exact AABB filtering.
        // This preserves completeness without flooding the narrowphase with
        // distant false positives.
        for (const auto large_index : overflow) {
            const auto& large = proxies[large_index];
            for (const auto& proxy : proxies)
                add_pair(large.id, large.bounds, proxy.id, proxy.bounds);
        }
        std::sort(pairs.begin(), pairs.end());
        pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
        return true;
    }

private:
    [[nodiscard]] bool to_cell(double coordinate, std::int64_t& result) const noexcept {
        const long double scaled = std::floor(
            static_cast<long double>(coordinate) / static_cast<long double>(cell_size_));
        const long double min_safe = static_cast<long double>(
            std::numeric_limits<std::int64_t>::min() + 1);
        const long double max_safe = static_cast<long double>(
            std::numeric_limits<std::int64_t>::max() - 1);
        if (!std::isfinite(scaled) || scaled < min_safe || scaled > max_safe) return false;
        result = static_cast<std::int64_t>(scaled);
        return true;
    }
    double cell_size_;
    std::size_t max_cells_per_proxy_;
};
} // namespace piz
