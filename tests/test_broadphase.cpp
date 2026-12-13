#include "engine/broadphase.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
}

void test_broadphase() {
    piz::UniformGridBroadphase2D grid(1.0, 16);
    std::vector<piz::BroadphasePair2D> pairs;
    const std::vector<piz::BroadphaseProxy2D> proxies{
        {9, {{-1.2, -0.2}, {0.2, 0.2}}},
        {2, {{-0.5, -0.5}, {0.5, 0.5}}},
        {7, {{4.0, 4.0}, {4.5, 4.5}}},
        {12, {{-1.0, -1.0}, {1.0, 1.0}}}
    };
    require(grid.compute_pairs(proxies, pairs), "Valid proxies must be accepted");
    require(std::is_sorted(pairs.begin(), pairs.end()), "Pairs must be deterministic and sorted");
    require(std::adjacent_find(pairs.begin(), pairs.end()) == pairs.end(),
            "Pairs must not contain duplicates");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{2, 9}) != pairs.end(),
            "Overlapping negative-coordinate proxies must be paired");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{2, 12}) != pairs.end(),
            "Multi-cell proxies must produce candidate pairs");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{7, 9}) == pairs.end(),
            "Distant proxies must not share grid candidates");

    const auto expected = pairs;
    auto reversed = proxies;
    std::reverse(reversed.begin(), reversed.end());
    require(grid.compute_pairs(reversed, pairs), "Reordered valid proxies must be accepted");
    require(pairs == expected, "Pair output must not depend on proxy input order");

    piz::UniformGridBroadphase2D limited(1.0, 1);
    const std::vector<piz::BroadphaseProxy2D> oversized{
        {1, {{-100.0, -100.0}, {100.0, 100.0}}},
        {3, {{50.0, 50.0}, {51.0, 51.0}}},
        {5, {{500.0, 500.0}, {501.0, 501.0}}}
    };
    require(limited.compute_pairs(oversized, pairs), "Oversized proxies must use fallback");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{1, 3}) != pairs.end(),
            "Fallback must retain possible pairs");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{1, 5}) == pairs.end(),
            "Fallback must reject distant non-overlapping proxies");

    // The explicit workspace overload must clear transient data while retaining
    // vector capacity when reused for subsequent simulation frames.
    piz::BroadphaseWorkspace2D workspace;
    require(limited.compute_pairs(oversized, pairs, workspace),
            "Workspace-backed broadphase must accept oversized proxies");
    const auto ids_capacity = workspace.ids.capacity();
    const auto entries_capacity = workspace.entries.capacity();
    const auto overflow_capacity = workspace.overflow.capacity();
    require(!workspace.overflow.empty(),
            "Workspace must record proxies that use the oversized fallback");
    const std::vector<piz::BroadphaseProxy2D> no_proxies;
    require(limited.compute_pairs(no_proxies, pairs, workspace),
            "Workspace must accept an empty proxy set after a dense fallback pass");
    require(pairs.empty() && workspace.ids.empty() && workspace.entries.empty() &&
            workspace.overflow.empty(),
            "Workspace-backed computation must clear stale frame data");
    require(workspace.ids.capacity() == ids_capacity &&
            workspace.entries.capacity() == entries_capacity &&
            workspace.overflow.capacity() == overflow_capacity,
            "Workspace buffers must retain their allocated capacity");
    require(limited.compute_pairs(oversized, pairs, workspace),
            "Workspace must be reusable after an empty frame");
    require(std::find(pairs.begin(), pairs.end(), piz::BroadphasePair2D{1, 3}) != pairs.end(),
            "Reused workspace must preserve valid oversized fallback pairs");

    const std::vector<piz::BroadphaseProxy2D> overlapping_oversized{
        {8, {{-100.0, -100.0}, {100.0, 100.0}}},
        {9, {{90.0, 90.0}, {110.0, 110.0}}},
        {10, {{300.0, 300.0}, {310.0, 310.0}}}
    };
    require(limited.compute_pairs(overlapping_oversized, pairs),
            "Multiple oversized proxies must be accepted");
    require(std::binary_search(pairs.begin(), pairs.end(), piz::BroadphasePair2D{8, 9}),
            "Overlapping oversized proxies must be paired");
    require(!std::binary_search(pairs.begin(), pairs.end(), piz::BroadphasePair2D{8, 10}),
            "Distant oversized proxies must be filtered");


    const std::vector<piz::BroadphaseProxy2D> touching{
        {30, {{0.0, 0.0}, {1.0, 1.0}}},
        {31, {{1.0, 0.25}, {2.0, 0.75}}}
    };
    require(grid.compute_pairs(touching, pairs),
            "Boundary-touching AABBs must be accepted");
    require(pairs == std::vector<piz::BroadphasePair2D>{{30, 31}},
            "Inclusive AABB boundary contact must remain a candidate");

    // Sharing a grid cell is not sufficient: separated AABBs must be filtered
    // before candidate pairs reach the narrowphase.
    const std::vector<piz::BroadphaseProxy2D> same_cell_separated{
        {20, {{0.10, 0.10}, {0.12, 0.12}}},
        {21, {{0.30, 0.10}, {0.32, 0.12}}},
        {22, {{0.11, 0.11}, {0.31, 0.31}}}
    };
    require(grid.compute_pairs(same_cell_separated, pairs),
            "Same-cell separated proxies must be accepted");
    require(pairs.size() == 2,
            "Only the two genuinely overlapping same-cell AABBs must be returned");
    require(std::binary_search(pairs.begin(), pairs.end(), piz::BroadphasePair2D{20, 22}) &&
            std::binary_search(pairs.begin(), pairs.end(), piz::BroadphasePair2D{21, 22}),
            "Same-cell AABB overlaps must be retained");

    // Coordinates outside the representable grid-index range use the
    // fallback without narrowing or losing overlapping pairs.
    const std::vector<piz::BroadphaseProxy2D> extreme_coordinates{
        {40, {{1.0e30, 1.0e30}, {1.0e30 + 1.0e15, 1.0e30 + 1.0e15}}},
        {41, {{1.0e30, 1.0e30}, {1.0e30 + 5.0e14, 1.0e30 + 5.0e14}}},
        {42, {{-1.0e30, -1.0e30}, {-1.0e30 + 1.0e15, -1.0e30 + 1.0e15}}}
    };
    require(grid.compute_pairs(extreme_coordinates, pairs),
            "Finite extreme-coordinate proxies must use the safe fallback");
    require(pairs == std::vector<piz::BroadphasePair2D>{{40, 41}},
            "Extreme-coordinate fallback must retain overlaps and filter distant proxies");
    auto reversed_extreme = extreme_coordinates;
    std::reverse(reversed_extreme.begin(), reversed_extreme.end());
    require(grid.compute_pairs(reversed_extreme, pairs) &&
            pairs == std::vector<piz::BroadphasePair2D>{{40, 41}},
            "Extreme-coordinate fallback must be deterministic under input reordering");

    const std::vector<piz::BroadphaseProxy2D> duplicate_ids{
        {4, {{0.0, 0.0}, {1.0, 1.0}}},
        {4, {{2.0, 2.0}, {3.0, 3.0}}}
    };
    require(!grid.compute_pairs(duplicate_ids, pairs), "Duplicate IDs must be rejected");
    require(pairs.empty(), "Failed computation must leave no stale pairs");

    const std::vector<piz::BroadphaseProxy2D> invalid{
        {1, {{2.0, 0.0}, {1.0, 1.0}}}
    };
    require(!grid.compute_pairs(invalid, pairs), "Invalid bounds must be rejected");
    require(!piz::UniformGridBroadphase2D(0.0).compute_pairs({}, pairs),
            "Zero cell size must be rejected");

    // Deterministic randomized completeness check: every true AABB overlap
    // must be returned, while non-overlapping cell neighbors are filtered.
    std::uint32_t random_state = 0x91E10DA5U;
    const auto next_random = [&random_state]() {
        random_state = random_state * 1664525U + 1013904223U;
        return random_state;
    };
    std::vector<piz::BroadphaseProxy2D> randomized;
    randomized.reserve(250);
    for (std::uint32_t i = 0; i < 250; ++i) {
        const double x = static_cast<double>(next_random() % 4000U) / 100.0 - 20.0;
        const double y = static_cast<double>(next_random() % 4000U) / 100.0 - 20.0;
        const double hx = static_cast<double>(next_random() % 180U) / 100.0 + 0.05;
        const double hy = static_cast<double>(next_random() % 180U) / 100.0 + 0.05;
        randomized.push_back({i + 1, {{x - hx, y - hy}, {x + hx, y + hy}}});
    }
    piz::UniformGridBroadphase2D randomized_grid(1.25, 64);
    require(randomized_grid.compute_pairs(randomized, pairs),
            "Randomized valid proxy set must be accepted");
    require(std::is_sorted(pairs.begin(), pairs.end()),
            "Randomized candidate pairs must be sorted");
    require(std::adjacent_find(pairs.begin(), pairs.end()) == pairs.end(),
            "Randomized candidate pairs must be unique");
    // Dense proxies span several cells; every pair must be emitted once.
    std::vector<piz::BroadphaseProxy2D> dense;
    dense.reserve(64);
    for (std::uint32_t i = 0; i < 64; ++i) {
        const double offset = static_cast<double>(i) * 0.0001;
        dense.push_back({1000U + i,
                         {{-1.0 + offset, -1.0 + offset},
                          {1.0 + offset, 1.0 + offset}}});
    }
    require(randomized_grid.compute_pairs(dense, pairs),
            "Dense proxy set must be accepted");
    require(pairs.size() == (64U * 63U) / 2U,
            "Dense candidate set must contain every unique pair");
    require(std::is_sorted(pairs.begin(), pairs.end()) &&
            std::adjacent_find(pairs.begin(), pairs.end()) == pairs.end(),
            "Dense candidate pairs must be sorted and unique");

    require(randomized_grid.compute_pairs(randomized, pairs),
            "Randomized proxy set must remain accepted after dense test");
    for (std::size_t i = 0; i < randomized.size(); ++i) {
        for (std::size_t j = i + 1; j < randomized.size(); ++j) {
            const auto& a = randomized[i].bounds;
            const auto& b = randomized[j].bounds;
            const bool overlaps = a.min.x <= b.max.x && a.max.x >= b.min.x &&
                                  a.min.y <= b.max.y && a.max.y >= b.min.y;
            if (overlaps) {
                const auto id_a = randomized[i].id;
                const auto id_b = randomized[j].id;
                const piz::BroadphasePair2D expected{
                    std::min(id_a, id_b), std::max(id_a, id_b)};
                require(std::binary_search(pairs.begin(), pairs.end(), expected),
                        "Broadphase must not miss a true AABB overlap");
            }
        }
    }
}
