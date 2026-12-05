#pragma once

#include "butter/physics3d/shapes.h"
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace butter::physics3d {

struct CcdSettings {
    bool enabled{true};
    bool bullets_only{false};
    int max_toi_iterations{24};
    float tolerance{1.0e-3f};
    float linear_slop{5.0e-3f};
    int max_substeps{8};
};

struct CcdStatistics {
    std::size_t sweeps{0};
    std::size_t toi_hits{0};
    std::size_t substeps{0};
    std::size_t fast_rejections{0}; // Moving pairs rejected by their swept bounds.
    // Sum of the time in each window before any body was held by the CCD budget.
    float advanced_time{0.0f};
    bool limited{false};
};

struct ShapeSweep {
    const Shape *shape{nullptr};
    Transform start{};
    Transform end{};
    float angular_radius{0.0f};

    Transform evaluate(float t) const {
        return {start.position + (end.position - start.position) * t,
                Quat::slerp(start.rotation, end.rotation, t).normalized()};
    }
};

struct SweepHit {
    bool hit{false};
    float fraction{1.0f};
    Vec3 point{};
    Vec3 normal{0.0f, 1.0f, 0.0f};
};

inline float quat_angle_between(const Quat &a, const Quat &b) {
    float dot = std::abs(a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z);
    dot = std::clamp(dot, 0.0f, 1.0f);
    return 2.0f * std::acos(dot);
}

// 3D Conservative Advancement Time-of-Impact (TOI) between two swept shapes.
inline SweepHit sweep_shapes(const ShapeSweep &a, const ShapeSweep &b,
                             const CcdSettings &settings = {}) {
    SweepHit result{};
    if (!a.shape || !b.shape)
        return result;

    // Handle Mesh on either side by sweeping against overlapping BVH triangles.
    if (const auto *mesh_b = std::get_if<Mesh>(b.shape)) {
        const AABB a0 = compute_aabb(*a.shape, a.start);
        const AABB a1 = compute_aabb(*a.shape, a.end);
        const AABB swept_world{a0.min.component_min(a1.min), a0.max.component_max(a1.max)};
        const Vec3 wc = swept_world.center();
        const Vec3 wh = swept_world.half_extents();
        const Mat3 R_inv = b.start.rotation.normalized().conjugate().to_mat3();
        const Vec3 lc = R_inv * (wc - b.start.position);
        const Vec3 lext{
            std::abs(R_inv.m[0][0]) * wh.x + std::abs(R_inv.m[0][1]) * wh.y + std::abs(R_inv.m[0][2]) * wh.z,
            std::abs(R_inv.m[1][0]) * wh.x + std::abs(R_inv.m[1][1]) * wh.y + std::abs(R_inv.m[1][2]) * wh.z,
            std::abs(R_inv.m[2][0]) * wh.x + std::abs(R_inv.m[2][1]) * wh.y + std::abs(R_inv.m[2][2]) * wh.z,
        };
        mesh_b->query_local_aabb({lc - lext, lc + lext}, [&](int ti) {
            const auto &tri = mesh_b->triangles[static_cast<std::size_t>(ti)];
            if (tri.i0 >= mesh_b->vertices.size() || tri.i1 >= mesh_b->vertices.size() ||
                tri.i2 >= mesh_b->vertices.size())
                return;
            const Shape tri_s{Convex({mesh_b->vertices[tri.i0], mesh_b->vertices[tri.i1], mesh_b->vertices[tri.i2]})};
            ShapeSweep sub_b{&tri_s, b.start, b.end, 0.0f};
            const SweepHit h = sweep_shapes(a, sub_b, settings);
            if (h.hit && (!result.hit || h.fraction < result.fraction))
                result = h;
        });
        return result;
    }
    if (std::holds_alternative<Mesh>(*a.shape)) {
        SweepHit h = sweep_shapes(b, a, settings);
        if (h.hit) h.normal = -h.normal;
        return h;
    }

    const Vec3 va = a.end.position - a.start.position;
    const Vec3 vb = b.end.position - b.start.position;
    const Vec3 rel_v = va - vb;
    const float ang_bound = quat_angle_between(a.start.rotation, a.end.rotation) * a.angular_radius +
                            quat_angle_between(b.start.rotation, b.end.rotation) * b.angular_radius;

    float t = 0.0f;
    const float target_tol = std::max(settings.tolerance, 1.0e-4f);
    for (int iter = 0; iter < settings.max_toi_iterations; ++iter) {
        const Transform ta = a.evaluate(t);
        const Transform tb = b.evaluate(t);
        const DistanceResult d = gjk_distance(*a.shape, ta, *b.shape, tb);
        const float max_closing = rel_v.dot(d.normal) + ang_bound;
        if (d.overlapping || d.distance <= target_tol) {
            if (t == 0.0f && max_closing <= 1.0e-6f)
                return result; // Already separating at t = 0
            result.hit = true;
            result.fraction = t;
            result.point = (d.point_a + d.point_b) * 0.5f;
            result.normal = d.normal;
            return result;
        }
        if (max_closing <= 1.0e-6f)
            return result; // Separating or stationary
        const float dt = std::max(d.distance - target_tol * 0.5f, 0.0f) / max_closing;
        t += std::max(dt, 1.0e-5f);
        if (t > 1.0f)
            return result;
    }
    return result;
}

} // namespace butter::physics3d
