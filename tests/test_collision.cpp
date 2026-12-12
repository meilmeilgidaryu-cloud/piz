#include "engine/collision.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
void require_finite_obb_manifold(const piz::CollisionManifold2D& manifold) {
    if (manifold.point_count == 0 || manifold.point_count > 2 ||
        !manifold.normal.is_finite() || !manifold.point.is_finite() ||
        !std::isfinite(manifold.penetration) || manifold.penetration < 0.0)
        throw std::runtime_error("OBB manifold must contain a finite valid contact set");
    for (std::size_t i = 0; i < manifold.point_count; ++i)
        if (!manifold.contact_points[i].is_finite())
            throw std::runtime_error("OBB contact points must be finite");
}
} // namespace

void test_collision() {
    piz::CollisionManifold2D manifold;
    const piz::CircleShape2D a{{0.0, 0.0}, 1.0};
    const piz::CircleShape2D b{{1.5, 0.0}, 1.0};
    if (!piz::collide(a, b, manifold))
        throw std::runtime_error("Overlapping circles must collide");
    if (std::abs(manifold.penetration - 0.5) > 1e-12 ||
        manifold.normal.x < 0.999 || manifold.point_count != 1)
        throw std::runtime_error("Circle manifold must report penetration, normal and one point");

    const piz::CircleShape2D touching{{2.0, 0.0}, 1.0};
    if (!piz::collide(a, touching, manifold) || manifold.penetration != 0.0)
        throw std::runtime_error("Touching circles must report zero penetration");
    const piz::CircleShape2D separated{{2.01, 0.0}, 1.0};
    if (piz::collide(a, separated, manifold))
        throw std::runtime_error("Separated circles must not collide");
    const piz::CircleShape2D coincident{{0.0, 0.0}, 0.5};
    if (!piz::collide(a, coincident, manifold) || !manifold.normal.is_finite())
        throw std::runtime_error("Coincident circles need a finite fallback normal");

    const piz::Aabb2D box_a{{0.0, 0.0}, {2.0, 2.0}};
    const piz::Aabb2D box_b{{1.5, 0.5}, {3.0, 1.5}};
    if (!piz::collide(box_a, box_b, manifold) ||
        std::abs(manifold.penetration - 0.5) > 1e-12 ||
        manifold.normal.x < 0.999 || manifold.point_count != 1)
        throw std::runtime_error("AABB overlap manifold is incorrect");
    const piz::Aabb2D box_touch{{2.0, 0.0}, {3.0, 1.0}};
    if (!piz::collide(box_a, box_touch, manifold) || manifold.penetration != 0.0)
        throw std::runtime_error("Touching AABBs must collide");
    const piz::Aabb2D box_far{{4.0, 4.0}, {5.0, 5.0}};
    if (piz::collide(box_a, box_far, manifold))
        throw std::runtime_error("Separated AABBs must not collide");

    const piz::OrientedBox2D obb_a{{-2.0, 1.0}, {2.0, 0.25}, 0.35};
    const piz::OrientedBox2D obb_b{{-1.0, 1.0}, {2.0, 0.25}, 0.35};
    if (!piz::collide(obb_a, obb_b, manifold) ||
        manifold.penetration <= 0.0 || !manifold.normal.is_finite() ||
        manifold.normal.x <= 0.0)
        throw std::runtime_error("Overlapping OBBs must produce a correctly oriented manifold");
    require_finite_obb_manifold(manifold);

    const piz::OrientedBox2D obb_touch{{-2.0 + 4.0 * std::cos(0.35),
                                        1.0 + 4.0 * std::sin(0.35)},
                                       {2.0, 0.25}, 0.35};
    if (!piz::collide(obb_a, obb_touch, manifold) ||
        std::abs(manifold.penetration) > 1e-10)
        throw std::runtime_error("Touching OBBs must report zero penetration");
    const piz::OrientedBox2D obb_far{{-2.0, 1.6}, {2.0, 0.25}, 0.35};
    if (piz::collide(obb_a, obb_far, manifold))
        throw std::runtime_error("Separated OBBs must not collide");

    const piz::OrientedBox2D face_a{{0.0, 0.0}, {1.0, 1.0}, 0.0};
    const piz::OrientedBox2D face_b{{1.5, 0.0}, {1.0, 1.0}, 0.0};
    if (!piz::collide(face_a, face_b, manifold) ||
        manifold.point_count != 2 ||
        std::abs(manifold.penetration - 0.5) > 1e-12 ||
        std::abs(manifold.point.x - 0.75) > 1e-12 ||
        std::abs(std::abs(manifold.contact_points[0].y) - 1.0) > 1e-12 ||
        std::abs(std::abs(manifold.contact_points[1].y) - 1.0) > 1e-12 ||
        std::abs(manifold.contact_points[0].y -
                 manifold.contact_points[1].y) < 1.0)
        throw std::runtime_error("Face-to-face OBB collision must produce two clipped contact points");

    // Swapping input order must swap the normal while preserving the world-space manifold.
    piz::CollisionManifold2D reversed_manifold;
    if (!piz::collide(face_b, face_a, reversed_manifold) ||
        reversed_manifold.point_count != 2 ||
        reversed_manifold.normal.x >= -0.999 ||
        (reversed_manifold.point - manifold.point).length_squared() > 1e-18)
        throw std::runtime_error("Reversing OBB order must reverse the normal without moving contacts");
    require_finite_obb_manifold(reversed_manifold);

    // Exercise clipping when SAT selects B's reference face (different orientations).
    const double angle = 0.5235987755982988;
    const piz::OrientedBox2D rotated_a{{0.0, 0.0}, {1.5, 0.35}, angle};
    const piz::OrientedBox2D rotated_b{
        rotated_a.center + piz::Vector2{std::cos(angle), std::sin(angle)} * 2.4,
        {1.5, 0.35}, angle};
    if (!piz::collide(rotated_a, rotated_b, manifold) ||
        manifold.point_count != 2 || manifold.normal.x <= 0.0)
        throw std::runtime_error("Rotated parallel OBB faces must produce two contacts");
    require_finite_obb_manifold(manifold);


    // Continuous AABB sweep: a fast body must report a normalized time of impact.
    piz::SweepHit2D sweep_hit;
    const piz::Aabb2D sweep_static{{0.0, 0.0}, {1.0, 1.0}};
    const piz::Aabb2D sweep_moving{{3.0, 0.25}, {4.0, 0.75}};
    if (!piz::sweep_aabb(sweep_static, sweep_moving, {},
                         {-4.0, 0.0}, sweep_hit) ||
        std::abs(sweep_hit.time - 0.5) > 1e-12 ||
        sweep_hit.normal.x < 0.999 || std::abs(sweep_hit.normal.y) > 1e-12)
        throw std::runtime_error("Swept AABB must detect fast horizontal impact and normal");

    const piz::Aabb2D sweep_left{{-3.0, 0.0}, {-2.0, 1.0}};
    const piz::Aabb2D sweep_right{{0.0, 0.0}, {1.0, 1.0}};
    if (!piz::sweep_aabb(sweep_left, sweep_right, {4.0, 0.0}, {},
                         sweep_hit) ||
        std::abs(sweep_hit.time - 0.5) > 1e-12 ||
        sweep_hit.normal.x <= 0.999)
        throw std::runtime_error("Swept AABB must account for motion of the first body");

    // Vertical downward sweep uses the Y slab and returns the opposing normal.
    const piz::Aabb2D sweep_above{{0.25, 3.0}, {0.75, 4.0}};
    if (!piz::sweep_aabb(sweep_static, sweep_above, {}, {0.0, -4.0},
                         sweep_hit) ||
        std::abs(sweep_hit.time - 0.5) > 1e-12 ||
        std::abs(sweep_hit.normal.x) > 1e-12 || sweep_hit.normal.y < 0.999)
        throw std::runtime_error("Swept AABB must detect vertical downward impact");

    // Negative coordinates and motion toward the obstacle exercise the opposite slab direction.
    const piz::Aabb2D sweep_leftward{{-4.0, 0.25}, {-3.0, 0.75}};
    if (!piz::sweep_aabb(sweep_static, sweep_leftward, {}, {6.0, 0.0},
                         sweep_hit) ||
        std::abs(sweep_hit.time - 0.5) > 1e-12 ||
        sweep_hit.normal.x > -0.999 || std::abs(sweep_hit.normal.y) > 1e-12)
        throw std::runtime_error("Swept AABB must handle negative starting coordinates with a -X normal");

    // Corner grazing is a valid time-of-impact event, not a missed collision.
    const piz::Aabb2D sweep_corner{{-2.0, 2.0}, {-1.0, 3.0}};
    if (!piz::sweep_aabb(sweep_static, sweep_corner, {}, {2.0, -2.0},
                         sweep_hit) ||
        std::abs(sweep_hit.time - 0.5) > 1e-12 ||
        !sweep_hit.normal.is_finite())
        throw std::runtime_error("Swept AABB must retain corner-grazing impacts");

    if (piz::sweep_aabb(sweep_static, sweep_moving, {}, {}, sweep_hit))
        throw std::runtime_error("Swept AABB must reject zero relative displacement");

    const piz::Aabb2D sweep_miss{{3.0, 3.0}, {4.0, 4.0}};
    if (piz::sweep_aabb(sweep_static, sweep_miss, {}, {-4.0, 0.0}, sweep_hit))
        throw std::runtime_error("Swept AABB must reject paths that miss on the other axis");
    if (piz::sweep_aabb(box_a, box_b, {}, {}, sweep_hit))
        throw std::runtime_error("Swept AABB must leave initial overlap to discrete collision");
    if (piz::sweep_aabb(sweep_static, sweep_moving,
                        {std::numeric_limits<double>::infinity(), 0.0},
                        {}, sweep_hit))
        throw std::runtime_error("Swept AABB must reject non-finite displacement");

    const piz::OrientedBox2D invalid_obb{{0.0, 0.0}, {0.0, 1.0}, 0.0};
    if (piz::collide(invalid_obb, obb_a, manifold))
        throw std::runtime_error("Invalid OBB extents must be rejected");

    const piz::CircleShape2D invalid{{0.0, 0.0},
        std::numeric_limits<double>::quiet_NaN()};
    if (piz::collide(invalid, a, manifold))
        throw std::runtime_error("Invalid circles must be rejected");
    const piz::Aabb2D inverted{{2.0, 0.0}, {1.0, 1.0}};
    if (piz::collide(inverted, box_a, manifold))
        throw std::runtime_error("Inverted AABBs must be rejected");
}
