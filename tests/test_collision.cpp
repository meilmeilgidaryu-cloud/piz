#include "engine/collision.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

void test_collision() {
    piz::CollisionManifold2D manifold;
    const piz::CircleShape2D a{{0.0, 0.0}, 1.0};
    const piz::CircleShape2D b{{1.5, 0.0}, 1.0};
    if (!piz::collide(a, b, manifold))
        throw std::runtime_error("Overlapping circles must collide");
    if (std::abs(manifold.penetration - 0.5) > 1e-12 ||
        manifold.normal.x < 0.999)
        throw std::runtime_error("Circle manifold must report penetration and normal");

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
        manifold.normal.x < 0.999)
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
    const piz::OrientedBox2D obb_touch{{-2.0 + 4.0 * std::cos(0.35),
                                        1.0 + 4.0 * std::sin(0.35)},
                                       {2.0, 0.25}, 0.35};
    if (!piz::collide(obb_a, obb_touch, manifold) ||
        std::abs(manifold.penetration) > 1e-10)
        throw std::runtime_error("Touching OBBs must report zero penetration");
    const piz::OrientedBox2D obb_far{{-2.0 - 0.0 * std::sin(0.35),
                                      1.0 + 0.6}, {2.0, 0.25}, 0.35};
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
