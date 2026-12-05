#pragma once

#include "butter/physics3d/shapes.h"
#include <algorithm>
#include <array>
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

enum class CcdFailure { ImpactBudget, NonConvergence, ZeroTimeRepeat };

struct CcdDiagnostic {
    CcdFailure reason{};
    std::size_t body_a{}, body_b{}; // Slot indices at the time of the event.
    float advanced_time{}, remaining_time{}; // Local island window, in seconds.
};

struct CcdStatistics {
    std::size_t sweeps{0};
    std::size_t toi_hits{0};
    std::size_t substeps{0};
    std::size_t fast_rejections{0}; // Moving pairs rejected by their swept bounds.
    // Sum of the time in each window before any body was held by the CCD budget.
    float advanced_time{0.0f};
    bool limited{false};
    std::size_t swept_islands{}, budget_exhausted{}, nonconvergent{}, zero_time_repeats{};
    // Longest interval held by any one island in the last step, in seconds.
    float remaining_time{};
    std::array<CcdDiagnostic, 8> diagnostics{};
    std::size_t diagnostic_count{};

    void record(CcdFailure reason, std::size_t a, std::size_t b, float elapsed, float remaining) {
        if (diagnostic_count < diagnostics.size())
            diagnostics[diagnostic_count++] = {reason, a, b, elapsed, remaining};
    }
};

inline float quat_angle_between(const Quat &a, const Quat &b) {
    float dot = std::abs(a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z);
    dot = std::clamp(dot, 0.0f, 1.0f);
    return 2.0f * std::acos(dot);
}

struct ShapeSweep {
    const Shape *shape{nullptr};
    Transform start{};
    Transform end{};
    float angular_radius{0.0f};
    Transform local{};
    // A simulated body supplies its actual angular travel, which may exceed pi.
    Vec3 angular_travel{};

    float angle() const {
        return angular_travel == Vec3{} ? quat_angle_between(start.rotation, end.rotation) : angular_travel.length();
    }

    Transform evaluate(float t) const {
        const float angle = angular_travel.length();
        const Quat rotation = angle > 1.0e-7f
            ? Quat::from_axis_angle(angular_travel / angle, angle * t) * start.rotation
            : Quat::slerp(start.rotation, end.rotation, t);
        const Transform body{start.position + (end.position - start.position) * t, rotation.normalized()};
        return compose_transform(body, local);
    }
};

struct SweepHit {
    bool hit{false};
    float fraction{1.0f};
    Vec3 point{};
    Vec3 normal{0.0f, 1.0f, 0.0f};
    bool nonconvergent{false};
    float safe_fraction{1.0f}; // Earliest uncertified trajectory segment.
};

// 3D Conservative Advancement Time-of-Impact (TOI) between two swept shapes.
inline SweepHit sweep_shapes(const ShapeSweep &a, const ShapeSweep &b,
                             const CcdSettings &settings = {}) {
    SweepHit result{};
    if (!a.shape || !b.shape)
        return result;

    // Handle Mesh on either side by sweeping against overlapping BVH triangles.
    if (const auto *mesh_b = triangle_surface(*b.shape)) {
        if (triangle_surface(*a.shape)) return result;
        const Transform mesh_start = b.evaluate(0);
        const AABB a0 = compute_aabb(*a.shape, a.evaluate(0));
        const AABB a1 = compute_aabb(*a.shape, a.evaluate(1));
        // Query in the mesh's starting frame, compensating for its translation.
        // Arc length bounds displacement of every point due to either rotation.
        const Vec3 travel_b = b.end.position - b.start.position;
        const float angular_pad = a.angle() * a.angular_radius +
                                  b.angle() * b.angular_radius;
        const Vec3 pad{angular_pad, angular_pad, angular_pad};
        const AABB swept_world{a0.min.component_min(a1.min - travel_b) - pad,
                               a0.max.component_max(a1.max - travel_b) + pad};
        const Vec3 wc = swept_world.center();
        const Vec3 wh = swept_world.half_extents();
        const Mat3 R_inv = mesh_start.rotation.normalized().conjugate().to_mat3();
        const Vec3 lc = R_inv * (wc - mesh_start.position);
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
            const Shape tri_s{Triangle{{mesh_b->vertices[tri.i0], mesh_b->vertices[tri.i1], mesh_b->vertices[tri.i2]}}};
            ShapeSweep sub_b{&tri_s, b.start, b.end, b.angular_radius, b.local, b.angular_travel};
            const SweepHit h = sweep_shapes(a, sub_b, settings);
            const bool failed = result.nonconvergent || h.nonconvergent;
            const float safe = std::min(result.safe_fraction, h.safe_fraction);
            if (h.hit && (!result.hit || h.fraction < result.fraction))
                result = h;
            result.nonconvergent = failed;
            result.safe_fraction = safe;
        });
        return result;
    }
    if (triangle_surface(*a.shape)) {
        SweepHit h = sweep_shapes(b, a, settings);
        if (h.hit) h.normal = -h.normal;
        return h;
    }

    const Vec3 va = a.end.position - a.start.position;
    const Vec3 vb = b.end.position - b.start.position;
    const Vec3 rel_v = va - vb;
    const float ang_bound = a.angle() * a.angular_radius +
                            b.angle() * b.angular_radius;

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
        const float next = t + dt;
        if (next <= t) break;
        t = next;
        if (t > 1.0f)
            return result;
    }
    result.safe_fraction = std::clamp(t, 0.0f, 1.0f);
    result.nonconvergent = true;
    return result;
}

} // namespace butter::physics3d
