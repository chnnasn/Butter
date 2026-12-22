#pragma once
#include <bit>

#include "butter/physics2d/shapes.h"
#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace butter::physics2d {

// Convex 2D CCD. Angles are unwrapped: a full revolution must remain 2*pi.
struct ShapeSweep {
    Transform start{}, end{};
    Transform local{};
    Transform at(float fraction) const {
        const float angle = start.angle + (end.angle - start.angle) * fraction;
        return {start.position + (end.position - start.position) * fraction +
                    rotate(local.position, angle),
                angle + local.angle};
    }
};
struct SweepHit {
    float fraction{};
    Vec2 normal{}, point{}; // normal from A to B
    bool converged{true};
};
enum class CCDMode {
    Disabled,
    Discrete,
    Speculative,
    BulletsOnly,
    Continuous,
    Adaptive
};
struct CcdSettings {
    bool enabled{true};
    int max_impacts{32}; // Per moving body, not per world.
    int max_iterations{64};
    float tolerance{0.0001f};
    bool tight_fixture_bounds{true};
    // Box2D-style opt-in mode: when true, run continuous TOI sweeping only when
    // at least one dynamic body is marked `bullet = true`. Non-bullet bodies
    // integrate discretely (`p += v * dt`), matching Box2D 2.4.1's default cost.
    bool bullets_only{false};
    CCDMode mode{CCDMode::Continuous};

    CcdSettings &set_mode(CCDMode m) {
        mode = m;
        switch (m) {
        case CCDMode::Disabled:
        case CCDMode::Discrete:
        case CCDMode::Speculative:
            enabled = false;
            bullets_only = false;
            break;
        case CCDMode::BulletsOnly:
            enabled = true;
            bullets_only = true;
            break;
        case CCDMode::Continuous:
        case CCDMode::Adaptive:
            enabled = true;
            bullets_only = false;
            break;
        }
        return *this;
    }
};
enum class CcdFailure { ImpactBudget, NonConvergence, ZeroTimeRepeat };
struct CcdDiagnostic {
    CcdFailure reason{};
    std::size_t body_a{}, body_b{}, collider_a{}, collider_b{};
    float advanced_time{}, remaining_time{};
    float normal_speed{}, angular_a{}, angular_b{}, separation{};
};
struct CcdStatistics {
    int impacts{};
    std::size_t sweeps{};
    std::size_t fixture_bounds_rejections{};
    std::size_t persistent_contacts{}; // Whole remaining trajectory certified on a contact plane.
    std::size_t bounds_tests{};
    // Overlap tests against stationary geometry, which is enumerated through its
    // own index rather than the mover sweep-and-prune. Reported separately
    // because it is the count that has to stay local when a scene adds walls.
    std::size_t stationary_tests{};
    bool limited{};
    float remaining_time{}; // Largest locally clamped interval, not discarded
                            // world time.
    float advanced_time{};
    std::size_t budget_exhaustions{}, non_convergences{}, zero_time_repeats{}, candidates{};
    std::vector<CcdDiagnostic> diagnostics;

    // Fold one window's counters into a running total. The continuous pass runs
    // once per integration window, so with sub-stepping enabled, publishing the
    // last window on its own would report a fraction of the frame's work as if
    // it were all of it. `advanced_time` sums because each window advanced its
    // own share of the frame; `limited` is an "any window needed the clamp"
    // flag, and the widest locally clamped interval is the one worth reporting.
    void accumulate(const CcdStatistics &window) {
        impacts += window.impacts;
        sweeps += window.sweeps;
        fixture_bounds_rejections += window.fixture_bounds_rejections;
        persistent_contacts += window.persistent_contacts;
        bounds_tests += window.bounds_tests;
        stationary_tests += window.stationary_tests;
        limited = limited || window.limited;
        remaining_time = std::max(remaining_time, window.remaining_time);
        advanced_time += window.advanced_time;
        budget_exhaustions += window.budget_exhaustions;
        non_convergences += window.non_convergences;
        zero_time_repeats += window.zero_time_repeats;
        candidates += window.candidates;
        diagnostics.insert(diagnostics.end(), window.diagnostics.begin(),
                           window.diagnostics.end());
    }
};

namespace ccd_detail {
// Conservative advancement needs a support function and a bounded projection,
// and a capsule has both in closed form: it is a segment plus a radius. It used
// to be missing from this list entirely, which meant a capsule was simply not
// swept -- a fast capsule passed straight through a thin floor while the
// discrete narrow phase happily generated its resting contact. Listing it here
// requires the three functions below to agree with `capsule_segment`, which
// they now do.
inline bool supported(const Shape &s) {
    return std::holds_alternative<Circle>(s) || std::holds_alternative<Box>(s) ||
           std::holds_alternative<Capsule>(s) ||
           (std::holds_alternative<Polygon>(s) && std::get<Polygon>(s).vertices.size() >= 3);
}
inline float radius(const Shape &s) {
    if (auto *c = std::get_if<Circle>(&s))
        return c->radius;
    if (auto *box = std::get_if<Box>(&s))
        return box->half_extents.length();
    if (auto *capsule = std::get_if<Capsule>(&s))
        return capsule->half_length + capsule->radius;
    float result = 0;
    const shape_detail::WorldVertices vertices(s, {});
    for (auto v : vertices.view())
        result = std::max(result, v.length());
    return result;
}
inline Vec2 support(const Shape &s, const Transform &t, Vec2 axis) {
    if (auto *c = std::get_if<Circle>(&s))
        return t.position + axis * c->radius;
    if (auto *capsule = std::get_if<Capsule>(&s))
        return capsule_support(*capsule, t, axis);
    const shape_detail::WorldVertices storage(s, t);
    const auto vertices = storage.view();
    float best = -std::numeric_limits<float>::infinity();
    Vec2 point = t.position;
    for (auto v : vertices)
        if (v.dot(axis) > best) {
            best = v.dot(axis);
            point = v;
        }
    return point;
}
struct Separation {
    float distance{-std::numeric_limits<float>::infinity()};
    Vec2 normal{1, 0}, point{};
};
template<bool WithPoint>
inline Separation separation_query(const Shape &a, const Transform &ta, const Shape &b,
                             const Transform &tb) {
    // A circle whose center projects onto an exterior face of an axis-aligned
    // box has a known closest feature. Floor/wall projection queries use this
    // case repeatedly. Corners, interior centers and rotated boxes use SAT.
    const bool circle_first = std::holds_alternative<Circle>(a);
    const auto *circle = std::get_if<Circle>(circle_first ? &a : &b);
    const auto *box = std::get_if<Box>(circle_first ? &b : &a);
    const Transform &tc = circle_first ? ta : tb, &tbx = circle_first ? tb : ta;
    if (circle && box && tbx.angle == 0) {
        const Vec2 h = box->half_extents;
        const Vec2 delta = tc.position - tbx.position;
        Vec2 outward{}, face = tc.position;
        if (std::abs(delta.x) < h.x && std::abs(delta.y) >= h.y) {
            outward.y = std::copysign(1.0f, delta.y);
            face.y = tbx.position.y + outward.y * h.y;
        } else if (std::abs(delta.y) < h.y && std::abs(delta.x) >= h.x) {
            outward.x = std::copysign(1.0f, delta.x);
            face.x = tbx.position.x + outward.x * h.x;
        }
        if (outward.x != 0 || outward.y != 0) {
            const Vec2 surface = tc.position - outward * circle->radius;
            return {(surface - face).dot(outward), circle_first ? -outward : outward,
                    (surface + face) * 0.5f};
        }
    }
    Separation result;
    // A capsule contributes its segment, not a tessellation. Building the
    // eighteen-gon here cost a heap allocation on every separation evaluation --
    // the innermost loop of conservative advancement -- and its facets are not
    // faces of the capsule anyway.
    std::array<Vec2, 2> capsule_a{}, capsule_b{};
    std::optional<shape_detail::WorldVertices> storage_a, storage_b;
    auto vertices_of = [](const Shape &shape, const Transform &t, auto &storage,
                          std::array<Vec2, 2> &capsule_storage) -> std::span<const Vec2> {
        if (const auto *capsule = std::get_if<Capsule>(&shape)) {
            const CapsuleSegment segment = capsule_segment(*capsule, t);
            capsule_storage = {segment.a, segment.b};
            return {capsule_storage.data(), capsule_storage.size()};
        }
        storage.emplace(shape, t);
        return storage->view();
    };
    const auto va = vertices_of(a, ta, storage_a, capsule_a);
    const auto vb = vertices_of(b, tb, storage_b, capsule_b);
    auto cached_support = [](const Shape &shape, const Transform &t,
                             std::span<const Vec2> vertices, Vec2 n) {
        if (auto *circle = std::get_if<Circle>(&shape))
            return t.position + n * circle->radius;
        // Exact, and deliberately *not* the vertex list: `vertices` for a capsule
        // is an eighteen-gon, and taking its support would put the separating
        // plane on a facet instead of on the round end the direction points at.
        if (auto *capsule = std::get_if<Capsule>(&shape))
            return capsule_support(*capsule, t, n);
        float best = -std::numeric_limits<float>::infinity();
        Vec2 point = t.position;
        for (auto v : vertices)
            if (v.dot(n) > best) {
                best = v.dot(n);
                point = v;
            }
        return point;
    };
    auto axis_test = [&](Vec2 axis) {
        if (axis.length_squared() < 1.0e-16f)
            return;
        axis = axis.normalized();
        for (Vec2 n : {axis, -axis}) {
            Vec2 pa = cached_support(a, ta, va, n), pb = cached_support(b, tb, vb, -n);
            float gap = (pb - pa).dot(n);
            if (gap > result.distance)
                result = {gap, n, (pa + pb) * 0.5f};
        }
    };
    auto faces = [&](std::span<const Vec2> vertices) {
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            Vec2 edge = vertices[(i + 1) % vertices.size()] - vertices[i];
            axis_test({-edge.y, edge.x});
        }
    };
    faces(va);
    faces(vb);
    // A capsule's rounded ends are not described by any face normal of either
    // shape: the separating plane for an end cap against a vertex runs through
    // the closest pair, not along an edge. `capsule_convex` reaches the same
    // answer by measuring distance instead, and these axes are what make the
    // separating-plane form agree with it, so the CCD gate and the discrete
    // contact cannot disagree about the same pair.
    auto capsule_axes = [&](const Shape &capsule_shape, const Transform &ct,
                            const Shape &other_shape, const Transform &ot,
                            std::span<const Vec2> other_vertices) {
        const auto *capsule = std::get_if<Capsule>(&capsule_shape);
        if (!capsule)
            return;
        const CapsuleSegment segment = capsule_segment(*capsule, ct);
        const Vec2 along = segment.b - segment.a;
        // The capsule's own flat sides.
        axis_test({-along.y, along.x});
        if (const auto *other_capsule = std::get_if<Capsule>(&other_shape)) {
            // Two rounded interiors: the perpendicular of the other segment is
            // the remaining face of the Minkowski difference.
            const Vec2 other_along = capsule_segment(*other_capsule, ot).b -
                                     capsule_segment(*other_capsule, ot).a;
            axis_test({-other_along.y, other_along.x});
            return;
        }
        if (std::holds_alternative<Circle>(other_shape)) {
            // A circle has no vertices, so the per-vertex loop below would leave
            // the direction from its centre to the barrel untested -- and that is
            // the one the support function maximises for a barrel resting against
            // a round side. Without it `separation` could report a gap smaller
            // than `capsule_circle` computes for the same pose, and the CCD gate
            // and the discrete contact would disagree.
            axis_test(ot.position - closest_on_segment(ot.position, segment.a, segment.b));
            return;
        }
        for (auto v : other_vertices)
            axis_test(v - closest_on_segment(v, segment.a, segment.b));
    };
    capsule_axes(a, ta, b, tb, vb);
    capsule_axes(b, tb, a, ta, va);
    if (std::holds_alternative<Circle>(a)) {
        if (std::holds_alternative<Circle>(b))
            axis_test(tb.position - ta.position);
        for (auto v : vb)
            axis_test(v - ta.position);
    }
    if (std::holds_alternative<Circle>(b))
        for (auto v : va)
            axis_test(v - tb.position);
    if (!std::isfinite(result.distance))
        axis_test({1, 0});
    if constexpr (!WithPoint) return result;
    const Vec2 tangent{-result.normal.y, result.normal.x};
    auto feature = [&](const Shape &shape, const Transform &t, std::span<const Vec2> vertices,
                       Vec2 n) {
        Vec2 p = cached_support(shape, t, vertices, n);
        float lo = std::numeric_limits<float>::infinity(), hi = -lo;
        if (std::holds_alternative<Circle>(shape))
            return std::make_pair(p.dot(tangent), p.dot(tangent));
        // A capsule's support is `radius` outside its face list, so the plane
        // through `p` is not the plane its own endpoints sit on. Comparing
        // without the offset left *no* vertex on the support plane for a barrel
        // at rest -- the whole tangent span came back as infinity.
        const auto *capsule = std::get_if<Capsule>(&shape);
        const float offset = capsule ? capsule->radius : 0.0f;
        for (auto v : vertices)
            if (p.dot(n) - v.dot(n) - offset < 1.0e-5f) {
                lo = std::min(lo, v.dot(tangent));
                hi = std::max(hi, v.dot(tangent));
            }
        return std::make_pair(lo, hi);
    };
    const auto [alo, ahi] = feature(a, ta, va, result.normal);
    const auto [blo, bhi] = feature(b, tb, vb, -result.normal);
    const float along = (std::max(alo, blo) + std::min(ahi, bhi)) * 0.5f;
    result.point = result.normal * result.point.dot(result.normal) + tangent * along;
    return result;
}
inline Separation separation(const Shape &a, const Transform &ta, const Shape &b, const Transform &tb) {
    return separation_query<true>(a, ta, b, tb);
}
// Bounds every projected vertex over the entire angular interval, including
// interior extrema. Endpoint-only checks would miss a rotating shape's return.
inline std::pair<double, double> projected_motion(const Shape &shape, const ShapeSweep &sweep,
                                                  Vec2 axis, Vec2 origin, Vec2 drift) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    const double start = sweep.start.angle, angle = double(sweep.end.angle) - start;
    const double linear = double(drift.x) * axis.x + double(drift.y) * axis.y;
    const double center = double(sweep.start.position.x - origin.x) * axis.x +
                          double(sweep.start.position.y - origin.y) * axis.y;
    // Common projection guards pair a centered shape with a stationary
    // floor. Their supports need no vertex transforms or angular extrema.
    if (sweep.local.position.x == 0 && sweep.local.position.y == 0) {
        if (const auto *circle = std::get_if<Circle>(&shape))
            return {center + std::min(0.0, linear) - circle->radius,
                    center + std::max(0.0, linear) + circle->radius};
        if (start == 0 && angle == 0 && sweep.local.angle == 0) {
            if (const auto *box = std::get_if<Box>(&shape)) {
                const double half = std::abs(double(axis.x)) * box->half_extents.x +
                                    std::abs(double(axis.y)) * box->half_extents.y;
                return {center + std::min(0.0, linear) - half,
                        center + std::max(0.0, linear) + half};
            }
        }
    }
    // A nonrotating shape has constant support along this axis.
    const double start_cos = std::cos(start), start_sin = std::sin(start);
    const double end_cos = angle == 0 ? start_cos : std::cos(start + angle);
    const double end_sin = angle == 0 ? start_sin : std::sin(start + angle);
    auto vertex = [&](Vec2 q) {
        double x = double(axis.x) * q.x + double(axis.y) * q.y;
        double y = double(axis.y) * q.x - double(axis.x) * q.y;
        if (angle == 0 || (q.x == 0 && q.y == 0)) {
            const double support = x * start_cos + y * start_sin;
            lo = std::min(lo, center + std::min(0.0, linear) + support);
            hi = std::max(hi, center + std::max(0.0, linear) + support);
            return;
        }
        auto sample = [&](double t) {
            double theta = start + angle * t;
            double value = center + linear * t + x * std::cos(theta) + y * std::sin(theta);
            lo = std::min(lo, value);
            hi = std::max(hi, value);
        };
        const double first = center + x * start_cos + y * start_sin;
        const double last = center + linear + x * end_cos + y * end_sin;
        lo = std::min({lo, first, last});
        hi = std::max({hi, first, last});
        // If the initial derivative cannot cross zero on [0,1], the
        // endpoints already contain the entire path. Bound |f''| on the
        // full interval before skipping the angular extremum search.
        const double extent = std::abs(x) + std::abs(y);
        const double slope = linear + angle * (y * start_cos - x * start_sin);
        const double roundoff = 8 * std::numeric_limits<double>::epsilon() *
                                (1 + std::abs(linear) + std::abs(angle) * extent);
        if (std::abs(slope) > angle * angle * extent + roundoff)
            return;
        constexpr double pi = 3.14159265358979323846;
        if (std::abs(angle) > 2 * pi) {
            // Constant-time conservative bound for arbitrarily many revolutions.
            double r = std::hypot(x, y);
            lo = std::min(lo, center + std::min(0.0, linear) - r);
            hi = std::max(hi, center + std::max(0.0, linear) + r);
            return;
        }
        double ca = angle * y, sa = -angle * x, r = std::hypot(ca, sa);
        if (r == 0 || std::abs(linear) > r)
            return;
        double phase = std::atan2(sa, ca), root = std::acos(std::clamp(-linear / r, -1.0, 1.0));
        double begin = std::min(start, start + angle), end = std::max(start, start + angle);
        for (double base : {phase - root, phase + root}) {
            double theta = base + std::ceil((begin - base) / (2 * pi)) * (2 * pi);
            for (int i = 0; i < 2 && theta <= end; ++i, theta += 2 * pi) {
                double t = (theta - start) / angle;
                if (t >= 0 && t <= 1)
                    sample(t);
            }
        }
    };
    if (auto *circle = std::get_if<Circle>(&shape)) {
        vertex(sweep.local.position);
        lo -= circle->radius;
        hi += circle->radius;
    } else if (auto *capsule = std::get_if<Capsule>(&shape)) {
        // Same shape as the circle case, for two points instead of one: bound the
        // segment over the whole sweep, then inflate by the radius. Tessellating
        // the capsule here instead would inflate a polygon that is inscribed in
        // the real one, so the certified interval would be too narrow and the
        // sweep could report a miss for a capsule that does touch.
        const Vec2 axis = rotate({0, capsule->half_length}, sweep.local.angle);
        vertex(sweep.local.position - axis);
        vertex(sweep.local.position + axis);
        lo -= capsule->radius;
        hi += capsule->radius;
    } else {
        const shape_detail::WorldVertices vertices(shape, sweep.local);
        for (auto q : vertices.view())
            vertex(q);
    }
    return {lo, hi};
}
inline bool separated_during_sweep(const Shape &a, const ShapeSweep &sa, const Shape &b,
                                   const ShapeSweep &sb, Vec2 normal, float tolerance) {
    // Remove common translation so a moving pair is not rejected merely because
    // its endpoints share a large displacement in world space.
    auto pa = projected_motion(a, sa, normal, sa.start.position, {});
    Vec2 relative = (sb.end.position - sb.start.position) - (sa.end.position - sa.start.position);
    auto pb = projected_motion(b, sb, normal, sa.start.position, relative);
    const double roundoff = 8 * std::numeric_limits<float>::epsilon() *
                            std::max({1.0, std::abs(pa.second), std::abs(pb.first)});
    return std::isfinite(pa.second) && std::isfinite(pb.first) &&
           pb.first - pa.second >= -double(tolerance) - roundoff;
}
inline AABB swept_bounds(const Shape &s, const ShapeSweep &sweep) {
    const float r = radius(s) + sweep.local.position.length();
    return {{std::min(sweep.start.position.x, sweep.end.position.x) - r,
             std::min(sweep.start.position.y, sweep.end.position.y) - r},
            {std::max(sweep.start.position.x, sweep.end.position.x) + r,
             std::max(sweep.start.position.y, sweep.end.position.y) + r}};
}
// An envelope for every fixture point over the whole interval. Translation
// is bounded by the endpoint union; rotation adds a chord-length upper bound.
// This is a proof of separation, never a displacement-based CCD disable switch.
inline AABB tight_swept_bounds(const Shape &shape, const ShapeSweep &sweep, float tolerance) {
    const auto a = compute_aabb(shape, sweep.at(0));
    const auto b = compute_aabb(shape, sweep.at(1));
    const float angle = std::abs(sweep.end.angle - sweep.start.angle);
    const float reach = radius(shape) + sweep.local.position.length();
    const float roundoff = 16 * std::numeric_limits<float>::epsilon() *
        std::max({1.0f, std::abs(a.min.x), std::abs(a.min.y), std::abs(a.max.x),
                  std::abs(a.max.y), std::abs(b.min.x), std::abs(b.min.y),
                  std::abs(b.max.x), std::abs(b.max.y)});
    const float pad = reach * std::min(angle, 2.0f) + tolerance + roundoff;
    return {{std::min(a.min.x, b.min.x) - pad, std::min(a.min.y, b.min.y) - pad},
            {std::max(a.max.x, b.max.x) + pad, std::max(a.max.y, b.max.y) + pad}};
}
} // namespace ccd_detail

// Conservative advancement of a separating plane. Rotation is bounded by the
// full angular travel times the radius about the body's pivot, including
// offsets. Initially overlapping shapes belong to the discrete penetration
// solver.
inline std::optional<SweepHit> sweep_shapes(const Shape &a, const ShapeSweep &sa, const Shape &b,
                                            const ShapeSweep &sb,
                                            const CcdSettings &settings = {}) {
    using namespace ccd_detail;
    if (!std::isfinite(settings.tolerance) || settings.tolerance <= 0)
        throw std::invalid_argument("CCD tolerance must be finite and positive");
    // BVH-accelerated continuous sweep against Mesh / Chain terrain.
    if (std::holds_alternative<Mesh>(b) && supported(a)) {
        const auto &mesh = std::get<Mesh>(b);
        const AABB world_box = swept_bounds(a, sa);
        const Transform tb0 = sb.at(0.0f);
        const Rot inv_r = inverse(Rot(tb0.angle));
        const Vec2 corners[4] = {
            rotate(Vec2{world_box.min.x, world_box.min.y} - tb0.position, inv_r),
            rotate(Vec2{world_box.max.x, world_box.min.y} - tb0.position, inv_r),
            rotate(Vec2{world_box.max.x, world_box.max.y} - tb0.position, inv_r),
            rotate(Vec2{world_box.min.x, world_box.max.y} - tb0.position, inv_r),
        };
        AABB local_box{corners[0], corners[0]};
        for (int k = 1; k < 4; ++k) {
            local_box.min.x = std::min(local_box.min.x, corners[k].x);
            local_box.min.y = std::min(local_box.min.y, corners[k].y);
            local_box.max.x = std::max(local_box.max.x, corners[k].x);
            local_box.max.y = std::max(local_box.max.y, corners[k].y);
        }
        // Account for any mesh motion if sb is non-stationary
        const Vec2 mesh_disp = sb.end.position - sb.start.position;
        local_box.min.x -= std::abs(mesh_disp.x);
        local_box.min.y -= std::abs(mesh_disp.y);
        local_box.max.x += std::abs(mesh_disp.x);
        local_box.max.y += std::abs(mesh_disp.y);
        std::optional<SweepHit> best;
        const auto &accel = mesh.acceleration();
        const Rot rot_b = Rot(tb0.angle);
        const Vec2 lin_rel =
            (sa.end.position - sa.start.position) - (sb.end.position - sb.start.position);
        mesh.visit(local_box, [&](std::uint32_t tri_idx) {
            if (tri_idx >= accel.triangle_edges.size() ||
                accel.triangle_edges[tri_idx] == 0xffffffffu)
                return; // Interior-only triangle has no exposed boundary.
            const Shape tri_shape{mesh.triangles[tri_idx]};
            if (auto hit = sweep_shapes(a, sa, tri_shape, sb, settings)) {
                // Ignore zero-time grazing hits when sliding parallel to a coplanar
                // terrain triangle (real impacts have positive closing linear motion).
                if (hit->fraction <= 1e-6f && lin_rel.dot(hit->normal) <= 1e-4f)
                    return;
                // Filter out hits against internal shared seams between adjacent
                // triangles: the hit normal (pointing a -> b, so -hit->normal is
                // mesh outward) must agree with an exposed boundary edge's outward normal.
                const Vec2 outward_world = -hit->normal;
                bool matches_boundary = false;
                for (std::uint32_t ei = accel.triangle_edges[tri_idx]; ei != 0xffffffffu;
                     ei = accel.boundary[ei].next_in_triangle) {
                    const Vec2 edge_out = rotate(accel.boundary[ei].outward, rot_b);
                    if (outward_world.dot(edge_out) > 0.5f) {
                        matches_boundary = true;
                        break;
                    }
                }
                if (!matches_boundary)
                    return;
                if (!best || hit->fraction < best->fraction)
                    best = hit;
            }
        });
        return best;
    }
    if (std::holds_alternative<Mesh>(a) && supported(b)) {
        auto hit = sweep_shapes(b, sb, a, sa, settings);
        if (hit) hit->normal = -hit->normal;
        return hit;
    }
    if (!supported(a) || !supported(b) || !swept_bounds(a, sa).overlaps(swept_bounds(b, sb)))
        return {};
    const float tolerance = std::max(settings.tolerance, 1.0e-6f);
    // Exact analytical slab sweep for pure-translation axis-aligned Box vs Box.
    // Eliminates iterative conservative advancement for fast axis-aligned bullets vs walls.
    if (const auto *ba = std::get_if<Box>(&a)) {
        if (const auto *bb = std::get_if<Box>(&b)) {
            if (sa.start.angle == 0.0f && sa.end.angle == 0.0f && sa.local.angle == 0.0f &&
                sb.start.angle == 0.0f && sb.end.angle == 0.0f && sb.local.angle == 0.0f) {
                const Vec2 pa0 = sa.start.position + sa.local.position;
                const Vec2 pb0 = sb.start.position + sb.local.position;
                const Vec2 va = sa.end.position - sa.start.position;
                const Vec2 vb = sb.end.position - sb.start.position;
                const Vec2 vrel = va - vb;
                const Vec2 ext = ba->half_extents + bb->half_extents;
                const Vec2 d0 = pa0 - pb0;
                const float ox = ext.x - std::abs(d0.x);
                const float oy = ext.y - std::abs(d0.y);
                // Only take the analytical slab fast path when strictly separated at t=0.
                // Resting/touching pairs keep the general conservative advancement path.
                if (ox >= -tolerance && oy >= -tolerance)
                    goto general_sweep;
                const float eps = 1.0e-9f;
                float tx0 = -std::numeric_limits<float>::infinity();
                float tx1 = std::numeric_limits<float>::infinity();
                float ty0 = -std::numeric_limits<float>::infinity();
                float ty1 = std::numeric_limits<float>::infinity();
                float nx = 0.0f, ny = 0.0f;
                const float ex = ext.x + tolerance * 0.5f;
                const float ey = ext.y + tolerance * 0.5f;
                if (std::abs(vrel.x) < eps) {
                    if (std::abs(d0.x) > ex)
                        return {};
                } else {
                    const float inv = 1.0f / vrel.x;
                    float t0 = (-ex - d0.x) * inv;
                    float t1 = (ex - d0.x) * inv;
                    nx = vrel.x > 0.0f ? 1.0f : -1.0f;
                    if (t0 > t1) std::swap(t0, t1);
                    tx0 = t0;
                    tx1 = t1;
                }
                if (std::abs(vrel.y) < eps) {
                    if (std::abs(d0.y) > ey)
                        return {};
                } else {
                    const float inv = 1.0f / vrel.y;
                    float t0 = (-ey - d0.y) * inv;
                    float t1 = (ey - d0.y) * inv;
                    ny = vrel.y > 0.0f ? 1.0f : -1.0f;
                    if (t0 > t1) std::swap(t0, t1);
                    ty0 = t0;
                    ty1 = t1;
                }
                const float t_enter = std::max(tx0, ty0);
                const float t_exit = std::min(tx1, ty1);
                if (t_enter <= t_exit && t_enter >= 0.0f && t_enter <= 1.0f) {
                    const float frac = t_enter;
                    Vec2 normal{};
                    if (tx0 >= ty0 && nx != 0.0f)
                        normal = {nx, 0.0f};
                    else if (ny != 0.0f)
                        normal = {0.0f, ny};
                    else
                        goto general_sweep;
                    if (vrel.dot(normal) <= 1.0e-8f)
                        return {};
                    const Vec2 pa = pa0 + va * frac;
                    const Vec2 pb = pb0 + vb * frac;
                    Vec2 pt{};
                    if (normal.x != 0.0f) {
                        const float x = pa.x + normal.x * ba->half_extents.x;
                        const float y0 = std::max(pa.y - ba->half_extents.y, pb.y - bb->half_extents.y);
                        const float y1 = std::min(pa.y + ba->half_extents.y, pb.y + bb->half_extents.y);
                        pt = {x, (y0 + y1) * 0.5f};
                    } else {
                        const float y = pa.y + normal.y * ba->half_extents.y;
                        const float x0 = std::max(pa.x - ba->half_extents.x, pb.x - bb->half_extents.x);
                        const float x1 = std::min(pa.x + ba->half_extents.x, pb.x + bb->half_extents.x);
                        pt = {(x0 + x1) * 0.5f, y};
                    }
                    return SweepHit{frac, normal, pt, true};
                }
                return {};
            }
        }
    }
general_sweep:
    const Vec2 relative =
        (sb.end.position - sb.start.position) - (sa.end.position - sa.start.position);
    const float angular =
        std::abs(sa.end.angle - sa.start.angle) *
            ((std::holds_alternative<Circle>(a) ? 0 : radius(a)) + sa.local.position.length()) +
        std::abs(sb.end.angle - sb.start.angle) *
            ((std::holds_alternative<Circle>(b) ? 0 : radius(b)) + sb.local.position.length());
    float fraction = 0;
    Separation distance;
    for (int iteration = 0; iteration < std::max(1, settings.max_iterations); ++iteration) {
        distance = separation(a, sa.at(fraction), b, sb.at(fraction));
        if (fraction == 0 && distance.distance < -tolerance)
            return {};
        const float closing = -relative.dot(distance.normal) + angular;
        if (closing <= 1.0e-8f)
            return {};
        if (distance.distance <= tolerance)
            return SweepHit{fraction, distance.normal, distance.point, true};
        const float advance = (distance.distance - tolerance * 0.5f) / closing;
        if (fraction + advance > 1)
            return {};
        if (advance <= 1.0e-7f || fraction + advance == fraction)
            return SweepHit{fraction, distance.normal, distance.point, false};
        fraction += advance;
    }
    // Do not turn a convergence/budget failure into a false negative.
    distance = separation(a, sa.at(fraction), b, sb.at(fraction));
    return SweepHit{fraction, distance.normal, distance.point, false};
}

// Non-owning views let builder bodies and engine-owned compound fixtures share
// the same TOI solver. The views and their pointed-to state must outlive the
// call.
struct CcdCollider {
    const Shape *shape{};
    Transform local{};
    float friction{0.5f}, restitution{}, restitution_threshold{};
    std::uint32_t group{1}, mask{0xffffffffu};
    bool trigger{};
    void *tag{};
};
struct CcdMotion {
    Transform *transform{};
    Vec2 *velocity{};
    float *angular_velocity{};
    bool *sleeping{};
    int *sleep_counter{};
    Vec2 local_center{}; // Centroid offset in body space; pure rotation pivots here.
    float inverse_mass{}, inverse_inertia{};
    bool dynamic{}, kinematic{}, bullet{};
    std::vector<CcdCollider> colliders;
    bool blocked{}; // Local conservative clamp, reset for each advance call.
    std::size_t support_obstacle{std::size_t(-1)};
    Vec2 support_normal{};
    bool moves() const { return !blocked && (kinematic || (dynamic && (!sleeping || !*sleeping))); }
    bool has_motion() const {
        return moves() &&
               ((velocity && (velocity->x != 0.0f || velocity->y != 0.0f)) ||
                (angular_velocity && *angular_velocity != 0.0f));
    }
    Vec2 linear() const { return moves() ? *velocity : Vec2{}; }
    float angular() const { return moves() ? *angular_velocity : 0; }
    // Terminal transform after `duration`. A rigid body rotates about its
    // centroid, so the body origin is recovered from the advanced centroid.
    Transform advanced(float duration) const {
        Transform result = *transform;
        const float angle = transform->angle + angular() * duration;
        if (local_center.x == 0 && local_center.y == 0)
            result.position = transform->position + linear() * duration;
        else {
            const Vec2 center = transform->position + rotate(local_center, Rot(transform->angle));
            result.position = center + linear() * duration - rotate(local_center, Rot(angle));
        }
        result.angle = angle;
        return result;
    }
    void integrate(float duration) { *transform = advanced(duration); }
    ShapeSweep sweep(float dt, const CcdCollider &f) const { return {*transform, advanced(dt), f.local}; }
    void wake() {
        if (dynamic && sleeping && *sleeping) {
            if (sleeping)
                *sleeping = false;
            if (sleep_counter)
                *sleep_counter = 0;
        }
    }
};
using CcdFilter = std::function<bool(const CcdCollider &, const CcdCollider &)>;
using CcdImpact = std::function<void(const CcdCollider &, const CcdCollider &, const SweepHit &)>;

// Caller-owned scratch storage; never shared between worlds or nested advances.
// Contents are reset per call, while vector capacity survives across steps.
struct CcdWorkspace {
    struct Hit {
        std::size_t i, j, fi, fj;
        SweepHit hit;
        float friction{-1.0f};
        float restitution{-1.0f};
    };
    struct Bounds {
        std::size_t i;
        AABB box;
    };
    struct ZeroHit {
        std::array<std::size_t, 4> key{};
        int count{0};
    };
    std::vector<int> counts;
    std::vector<ZeroHit> zero_hits;
    static int bump_zero_hit(std::vector<ZeroHit> &hits, const std::array<std::size_t, 4> &key) {
        for (auto &entry : hits)
            if (entry.key == key)
                return ++entry.count;
        hits.push_back({key, 1});
        return 1;
    }
    std::vector<Bounds> bounds;
    std::vector<Hit> hits;
    std::vector<std::size_t> statics;
    // The split of the group into the bodies that can move and the geometry
    // that cannot. It is derived once per call rather than rediscovered inside
    // every advance iteration, and it is where a change in the split is
    // noticed: a body that was created, destroyed or flipped between static and
    // dynamic changes the count, which invalidates the cached index below
    // without the caller having to report it.
    std::vector<std::size_t> movers;
    // Bounds of the bodies that cannot move, sorted on one axis. A stationary
    // body's swept extent does not depend on how much of the step is left, and
    // in a scene of walls and terrain it does not change between steps either,
    // so it is built once and reused. Rebuilding it inside every advance
    // iteration was the entire reason a world with eight thousand static
    // obstacles spent most of a 300-frame run inside CCD.
    std::vector<Bounds> stationary;
    std::vector<float> stationary_prefix_max;
    AABB stationary_total{};
    // The entries of `stationary` the mover sweep line currently touches.
    std::vector<std::size_t> stationary_active;
    bool stationary_valid{false};
    // Axis `stationary` is ordered on, or -1 when it is not ordered at all.
    // The mover sweep picks the axis with the wider spread, which can differ
    // from the stationary set's own, so the order is redone when it does.
    int stationary_axis{-1};
    std::size_t stationary_seen{0};

    // --- Swept-island partition ---
    // `active` is what actually moves this step; `sleepers` is the dynamics it
    // is not moving, which only a bullet or a kinematic body can still reach.
    // A sleeping body cannot be left out of the picture the way a wall can, so
    // it is exactly the question of who can still reach one that decides whether
    // the partition is taken at all.
    std::vector<std::size_t> active, sleepers;
    std::vector<Bounds> sleeper_bounds;
    std::vector<std::size_t> sleeper_line;
    // One swept bound per mover, over the whole step rather than the remaining
    // part of it. It only decides which movers can possibly interact, and that
    // answer must not shrink as impacts are resolved.
    std::vector<Bounds> island_bounds;
    // Disjoint set over `island_bounds`, plus the sweep-and-prune that decides
    // which movers are even worth unioning.
    std::vector<std::size_t> island_parent, island_order, island_line;
    // The partition, indexed by body so that the group scheduler can read it
    // without knowing how the islands were discovered, and laid out as
    // island -> its members so that neither the swept bounds nor the integration
    // has to walk the whole group once per island.
    std::vector<std::size_t> island_of, island_root, island_size, body_island, island_offset,
        island_cursor, island_members;
};

// Optional swept-island partition of a group's movers. Bodies carrying the same
// island number are solved on one timeline; different numbers never see each
// other at all, so the group is solved one island at a time instead of advancing
// every mover to the earliest impact and then rescanning all of them. An empty
// partition means one island, which is what a caller that does not partition
// gets, and it leaves the sweep exactly as it was.
//
// `vertical` is the ordering axis for the whole partition. Choosing it per
// island would let the stationary index be re-sorted once per island, which is
// the one thing that has to stay proportional to the world rather than to the
// number of islands.
struct CcdIslands {
    static constexpr std::size_t kSkipIsland = std::size_t(-1);
    const std::size_t *of{};
    std::size_t islands{};
    bool vertical{};
};

template <class Fn>
inline bool ccd_callable_active(const Fn &fn) {
    if constexpr (std::is_constructible_v<bool, const Fn &>)
        return static_cast<bool>(fn);
    else
        return true;
}

template <class Filter, class Impact, class StationaryQuery = std::nullptr_t>
inline CcdStatistics advance_continuous_group_impl(std::vector<CcdMotion> &bodies, float dt,
                                                   const CcdSettings &settings,
                                                   const Filter &filter, const Impact &impact,
                                                   CcdWorkspace *workspace,
                                                   bool stationary_changed,
                                                   const CcdIslands &islands,
                                                   const std::vector<std::uint32_t> *nonstatic_slots = nullptr,
                                                   const StationaryQuery &stationary_query = nullptr) {
    std::optional<CcdWorkspace> local;
    auto &scratch = workspace ? *workspace : local.emplace();
    CcdStatistics stats;
    if (!std::isfinite(dt) || dt <= 0)
        return stats;
    const bool partitioned = islands.of != nullptr && islands.islands != 0;
    const std::size_t island_count = partitioned ? islands.islands : 1;
    // A different subset of active movers can reach obstacles each window.
    // Size scratch once for that active population rather than each subset.
    const auto active_capacity = std::bit_ceil(std::max(scratch.active.size(), island_count));
    scratch.movers.reserve(active_capacity);
    scratch.island_offset.reserve(active_capacity + 1);
    scratch.island_cursor.reserve(active_capacity);
    scratch.island_members.reserve(active_capacity);
    scratch.hits.reserve(active_capacity);
    scratch.bounds.reserve(active_capacity);
    // A body's island, or 0 when the caller did not partition.
    auto island_of_body = [&](std::size_t i) {
        return partitioned ? islands.of[i] : std::size_t(0);
    };
    // ... and once that split is known, each island's movers in one contiguous
    // run.
    auto &island_offset = scratch.island_offset;
    auto &island_members = scratch.island_members;
    auto &movers = scratch.movers;
    {
        // One pass over the group separates what can move from what cannot, and
        // notices a change in that split. Nothing moves a body between the two
        // lists inside an advance, so the list survives the whole call.
        movers.clear();
        std::size_t immovable = 0;
        if (nonstatic_slots) {
            for (std::uint32_t idx : *nonstatic_slots) {
                const std::size_t i = idx;
                if (i < bodies.size() && (bodies[i].dynamic || bodies[i].kinematic)) {
                    if (!partitioned || islands.of[i] != CcdIslands::kSkipIsland)
                        movers.push_back(i);
                }
            }
            immovable = bodies.size() >= nonstatic_slots->size() ? (bodies.size() - nonstatic_slots->size()) : 0;
        } else {
            for (std::size_t i = 0; i < bodies.size(); ++i)
                if (bodies[i].dynamic || bodies[i].kinematic) {
                    if (!partitioned || islands.of[i] != CcdIslands::kSkipIsland)
                        movers.push_back(i);
                } else
                    ++immovable;
        }
        if (immovable != scratch.stationary_seen)
            scratch.stationary_valid = false;
    }
    constexpr bool kHasStationaryQuery = !std::is_same_v<std::decay_t<StationaryQuery>, std::nullptr_t>;
    bool use_tree_query = false;
    if constexpr (kHasStationaryQuery) {
        const std::size_t est_static = nonstatic_slots
                                           ? (bodies.size() >= nonstatic_slots->size()
                                                  ? bodies.size() - nonstatic_slots->size()
                                                  : 0)
                                           : bodies.size();
        use_tree_query = (est_static > 64);
    }
    {
        // Testing every mover against every island instead would cost a pass
        // over the group per island, which is the same rescans the partition
        // exists to remove.
        island_offset.assign(island_count + 1, 0);
        for (std::size_t index : movers)
            ++island_offset[island_of_body(index) + 1];
        for (std::size_t id = 0; id < island_count; ++id)
            island_offset[id + 1] += island_offset[id];
        island_members.resize(movers.size());
        auto &cursor = scratch.island_cursor;
        cursor.assign(island_offset.begin(), island_offset.end() - 1);
        for (std::size_t index : movers)
            island_members[cursor[island_of_body(index)]++] = index;
    }
    auto advance = [&](std::size_t island, float duration) {
        for (std::size_t k = island_offset[island]; k < island_offset[island + 1]; ++k)
            if (bodies[island_members[k]].moves())
                bodies[island_members[k]].integrate(duration);
    };
    for (std::size_t idx : movers)
        bodies[idx].blocked = false;
    if (!settings.enabled) {
        for (std::size_t island = 0; island < island_count; ++island)
            advance(island, dt);
        stats.advanced_time = dt;
        return stats;
    }
    auto &counts = scratch.counts;
    if (counts.size() < bodies.size())
        counts.assign(bodies.size(), 0);
    for (std::size_t idx : movers)
        counts[idx] = 0;
    auto &zero_hits = scratch.zero_hits;
    zero_hits.clear();
    auto &bounds = scratch.bounds;
    bounds.reserve(movers.size());
    auto &stationary = scratch.stationary;
    auto &stationary_prefix_max = scratch.stationary_prefix_max;
    if (stationary_changed)
        scratch.stationary_valid = false;
    auto &hits = scratch.hits;
    hits.reserve(movers.size());
    auto sort_stationary = [&](bool vertical) {
        std::sort(stationary.begin(), stationary.end(), [vertical](const auto &a, const auto &b) {
            const float la = vertical ? a.box.min.y : a.box.min.x;
            const float lb = vertical ? b.box.min.y : b.box.min.x;
            return la == lb ? a.i < b.i : la < lb;
        });
        stationary_prefix_max.resize(stationary.size());
        float running = -std::numeric_limits<float>::infinity();
        for (std::size_t k = 0; k < stationary.size(); ++k) {
            const float u = vertical ? stationary[k].box.max.y : stationary[k].box.max.x;
            if (u > running)
                running = u;
            stationary_prefix_max[k] = running;
        }
        scratch.stationary_axis = vertical ? 1 : 0;
    };
    // Bodies that cannot move at all are indexed separately. Their bound is the
    // same in every advance iteration, and behind a wall or terrain it is the
    // same across steps, so rebuilding them on the mover sweep-and-prune was
    // pure waste: with eight thousand parked platforms the mover sweep spent
    // its time re-deriving the bounds of obstacles it could not touch.
    auto stationary_index = [&] {
        if (scratch.stationary_valid)
            return;
        stationary.clear();
        scratch.stationary_seen = 0;
        Vec2 low{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()};
        Vec2 high{-low.x, -low.y};
        AABB all{};
        bool has_any = false;
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            auto &x = bodies[i];
            if (x.dynamic || x.kinematic)
                continue;
            ++scratch.stationary_seen;
            bool initialized = false;
            AABB total{};
            for (auto &f : x.colliders) {
                auto box = compute_aabb(*f.shape, x.sweep(0.0f, f).at(0));
                const float reach = x.local_center.length();
                box.min -= Vec2{reach, reach};
                box.max += Vec2{reach, reach};
                if (!initialized) {
                    total = box;
                    initialized = true;
                } else {
                    total.min.x = std::min(total.min.x, box.min.x);
                    total.min.y = std::min(total.min.y, box.min.y);
                    total.max.x = std::max(total.max.x, box.max.x);
                    total.max.y = std::max(total.max.y, box.max.y);
                }
            }
            if (!initialized)
                continue;
            stationary.push_back({i, total});
            if (!has_any) {
                all = total;
                has_any = true;
            } else {
                all.min.x = std::min(all.min.x, total.min.x);
                all.min.y = std::min(all.min.y, total.min.y);
                all.max.x = std::max(all.max.x, total.max.x);
                all.max.y = std::max(all.max.y, total.max.y);
            }
            Vec2 center = (total.min + total.max) * .5f;
            low.x = std::min(low.x, center.x);
            low.y = std::min(low.y, center.y);
            high.x = std::max(high.x, center.x);
            high.y = std::max(high.y, center.y);
        }
        scratch.stationary_total = has_any ? all : AABB{{1, 1}, {-1, -1}};
        // Ordered on the axis the stationary set itself spreads along, which is
        // stable for as long as the set is, so the sort is paid once.
        sort_stationary(high.y - low.y > high.x - low.x);
        scratch.stationary_valid = true;
    };
    if (!use_tree_query) {
        stationary_index();
        if (partitioned && !stationary.empty() && scratch.stationary_axis != (islands.vertical ? 1 : 0))
            sort_stationary(islands.vertical);
    }
    // Solve one island at a time. Every mover belongs to exactly one island,
    // and no two islands can see each other, so each is carried to its own end
    // of step. Advancing the whole group to the earliest impact and then
    // rescanning every mover is what made an unrelated bullet expensive.
    for (std::size_t island = 0; island < island_count; ++island) {
        const std::size_t island_begin = island_offset[island];
        const std::size_t island_end = island_offset[island + 1];
        if (island_begin == island_end)
            continue;
        // Fast path: a single-mover island with no stationary geometry cannot
        // collide with anything at all; integrate it directly.
        if (island_end - island_begin == 1) {
            auto &single = bodies[island_members[island_begin]];
            if (!single.has_motion())
                continue;
            if (!use_tree_query && stationary.empty()) {
                single.integrate(dt);
                continue;
            }
        }
        float remaining = dt;
        zero_hits.clear();

        while (remaining > 0) {
            hits.clear();
            bounds.clear();
            float earliest = 1;
            // Sweep-and-prune over the movers; their swept extent depends on how
            // much of the step is left, so this is rebuilt after every impulse.
            for (std::size_t m = island_begin; m < island_end; ++m) {
                const std::size_t index = island_members[m];
                auto &x = bodies[index];
                bool initialized = false;
                AABB total{};
                for (auto &f : x.colliders) {
                    auto sweep = x.sweep(remaining, f);
                    // Rotation pivots on the centroid, so the bound must also cover
                    // the lever from the body origin to the centroid.
                    const float reach = x.local_center.length();
                    auto box = std::abs(sweep.end.angle - sweep.start.angle) < 1e-8f
                                   ? compute_aabb(*f.shape, sweep.at(0))
                                   : ccd_detail::swept_bounds(*f.shape, sweep);
                    box.min -= Vec2{reach, reach};
                    box.max += Vec2{reach, reach};
                    if (std::abs(sweep.end.angle - sweep.start.angle) < 1e-8f) {
                        auto end = compute_aabb(*f.shape, sweep.at(1));
                        box.min.x = std::min(box.min.x, end.min.x);
                        box.min.y = std::min(box.min.y, end.min.y);
                        box.max.x = std::max(box.max.x, end.max.x);
                        box.max.y = std::max(box.max.y, end.max.y);
                    }
                    if (!initialized) {
                        total = box;
                        initialized = true;
                    } else {
                        total.min.x = std::min(total.min.x, box.min.x);
                        total.min.y = std::min(total.min.y, box.min.y);
                        total.max.x = std::max(total.max.x, box.max.x);
                        total.max.y = std::max(total.max.y, box.max.y);
                    }
                }
                if (initialized)
                    bounds.push_back({index, total});
            }
            if (!use_tree_query && bounds.size() == 1 && !scratch.stationary_total.overlaps(bounds[0].box)) {
                advance(island, remaining);
                break;
            }
            // Select the axis with the greater center spread. A tall stack should
            // not enumerate every pair merely because their X projections overlap.
            // When there is only a single mover, keep the stationary index's
            // existing sort axis so large static scenes never re-sort every step.
            bool vertical = partitioned
                                ? islands.vertical
                                : (bounds.size() <= 1 && scratch.stationary_axis == 1);
            if (!partitioned && bounds.size() > 1) {
                Vec2 low{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()};
                Vec2 high{-low.x, -low.y};
                for (auto &entry : bounds) {
                    Vec2 center = (entry.box.min + entry.box.max) * .5f;
                    low.x = std::min(low.x, center.x);
                    low.y = std::min(low.y, center.y);
                    high.x = std::max(high.x, center.x);
                    high.y = std::max(high.y, center.y);
                }
                vertical = high.y - low.y > high.x - low.x;
            }
            auto lower = [&](const AABB &b) { return vertical ? b.min.y : b.min.x; };
            auto upper = [&](const AABB &b) { return vertical ? b.max.y : b.max.x; };
            if (bounds.size() > 1) {
                std::sort(bounds.begin(), bounds.end(), [&](auto &a, auto &b) {
                    return lower(a.box) == lower(b.box) ? a.i < b.i : lower(a.box) < lower(b.box);
                });
            }
            // One body pair, from the bounds that let it through to the impulse it
            // produces. The two bodies can come from either list -- two movers, or
            // a mover against the immovable geometry -- so this takes indices
            // rather than sweep entries.
            auto test_pair = [&](std::size_t i, std::size_t j) {
                    auto &x = bodies[i];
                    auto &y = bodies[j];
                    if ((!x.dynamic && !y.dynamic) || (!x.moves() && !y.moves()) ||
                        (x.dynamic && y.dynamic && !x.bullet && !y.bullet))
                        return;
                    ++stats.candidates;
                    for (std::size_t fi = 0; fi < x.colliders.size(); ++fi)
                        for (std::size_t fj = 0; fj < y.colliders.size(); ++fj) {
                            auto &fx = x.colliders[fi];
                            auto &fy = y.colliders[fj];
                            if (fx.trigger || fy.trigger || !(fx.group & fy.mask) ||
                                !(fy.group & fx.mask) ||
                                (ccd_callable_active(filter) && !filter(fx, fy)))
                                continue;
                            if (settings.tight_fixture_bounds &&
                                ccd_detail::supported(*fx.shape) && ccd_detail::supported(*fy.shape) &&
                                !ccd_detail::tight_swept_bounds(*fx.shape, x.sweep(remaining, fx), settings.tolerance)
                                    .overlaps(ccd_detail::tight_swept_bounds(*fy.shape, y.sweep(remaining, fy), settings.tolerance))) {
                                ++stats.fixture_bounds_rejections;
                                continue;
                            }
                            // A known support supplies a candidate separating axis.
                            // Certify the *entire* relative sweep on that axis, even
                            // for tiny translations or rotating, off-center shapes.
                            if (!x.bullet && x.support_obstacle == j && !y.dynamic && !y.kinematic &&
                                ccd_detail::supported(*fx.shape) && ccd_detail::supported(*fy.shape) &&
                                ccd_detail::separated_during_sweep(*fx.shape, x.sweep(remaining, fx),
                                    *fy.shape, y.sweep(remaining, fy), x.support_normal, 0)) {
                                ++stats.persistent_contacts;
                                continue;
                            }
                            ++stats.sweeps;
                            auto hit = sweep_shapes(*fx.shape, x.sweep(remaining, fx), *fy.shape,
                                                    y.sweep(remaining, fy), settings);
                            if (!hit && ccd_detail::supported(*fx.shape) &&
                                ccd_detail::supported(*fy.shape)) {
                                auto initial = ccd_detail::separation(*fx.shape, x.sweep(0, fx).at(0),
                                                                      *fy.shape, y.sweep(0, fy).at(0));
                                // A discrete resting overlap must not disable motion
                                // protection under pressure from the rest of a stack.
                                if (initial.distance < -settings.tolerance)
                                    hit = SweepHit{0, initial.normal, initial.point, true};
                            }
                            if (!hit)
                                continue;
                            float hit_friction = std::sqrt(std::max(0.0f, fx.friction * fy.friction));
                            float hit_restitution = std::max(fx.restitution, fy.restitution);
                            if constexpr (std::is_invocable_r_v<bool, Filter, const CcdCollider &,
                                                                const CcdCollider &,
                                                                const SweepHit &, float &, float &>) {
                                if (!filter(fx, fy, *hit, hit_friction, hit_restitution))
                                    continue;
                            } else if constexpr (std::is_invocable_r_v<bool, Filter, const CcdCollider &,
                                                                       const CcdCollider &,
                                                                       const SweepHit &>) {
                                if (!filter(fx, fy, *hit))
                                    continue;
                            }
                            auto start_separation = ccd_detail::separation(
                                *fx.shape, x.sweep(0, fx).at(0), *fy.shape, y.sweep(0, fy).at(0));
                            const float contact_depth =
                                hit->fraction == 0
                                    ? std::max(settings.tolerance, -start_separation.distance)
                                    : settings.tolerance;
                            {
                                if (ccd_detail::separated_during_sweep(
                                        *fx.shape, x.sweep(remaining, fx), *fy.shape,
                                        y.sweep(remaining, fy), hit->normal, contact_depth)) {
                                    ++stats.persistent_contacts;
                                    continue;
                                }
                            }
                            if (hit->fraction == 0 || !hit->converged) {
                                // The current corner may be separating while another
                                // corner returns later. Advance only a certified prefix
                                // instead of repeatedly resolving the current t=0 point.
                                auto sx = x.sweep(remaining, fx), sy = y.sweep(remaining, fy);
                                auto prefix = [](ShapeSweep sweep, float t) {
                                    sweep.end = {sweep.start.position +
                                                     (sweep.end.position - sweep.start.position) * t,
                                                 sweep.start.angle +
                                                     (sweep.end.angle - sweep.start.angle) * t};
                                    return sweep;
                                };
                                const float initial_gap =
                                    ccd_detail::separation(*fx.shape, sx.at(0), *fy.shape, sy.at(0))
                                        .distance;
                                // Re-entry uses an inner tolerance, leaving room for
                                // roundoff before the persistent-contact certificate.
                                const float prefix_tolerance =
                                    std::min(contact_depth,
                                             .5f * (contact_depth + std::max(0.0f, -initial_gap)));
                                float lo = 0, hi = 1;
                                for (int iteration = 0;
                                     iteration < std::min(24, std::max(1, settings.max_iterations));
                                     ++iteration) {
                                    float mid = (lo + hi) * .5f;
                                    if (ccd_detail::separated_during_sweep(
                                            *fx.shape, prefix(sx, mid), *fy.shape, prefix(sy, mid),
                                            hit->normal, prefix_tolerance))
                                        lo = mid;
                                    else
                                        hi = mid;
                                }
                                // Stay inside the proved interval without inventing an early
                                // collision a macroscopic distance from the surface.
                                float fraction = std::nextafter(lo, 0.0f);
                                if (fraction > 1e-6f) {
                                    auto next = ccd_detail::separation(*fx.shape, sx.at(fraction),
                                                                       *fy.shape, sy.at(fraction));
                                    if (next.distance <= 2 * settings.tolerance)
                                        hit = SweepHit{fraction, next.normal, next.point, true};
                                }
                            }
                            earliest = std::min(earliest, hit->fraction);
                            hits.push_back({i, j, fi, fj, *hit, hit_friction, hit_restitution});
                        }
            };
            // Two movers. The list is ordered on the axis with the wider spread, so
            // a mover is only paired with the entries whose projection reaches it.
            for (std::size_t bi = 0; bi < bounds.size(); ++bi)
                for (std::size_t bj = bi + 1;
                     bj < bounds.size() && lower(bounds[bj].box) <= upper(bounds[bi].box); ++bj) {
                    ++stats.bounds_tests;
                    if (!bounds[bi].box.overlaps(bounds[bj].box))
                        continue;
                    test_pair(std::min(bounds[bi].i, bounds[bj].i),
                              std::max(bounds[bi].i, bounds[bj].i));
                }
            // And the movers against the immovable geometry. This is the pairing
            // that has to stay local: a scene of walls, platforms and terrain is
            // mostly obstacles no mover can reach, and the answer to "which ones can
            // this mover reach" must not be "all of them, every iteration". Both
            // lists are ordered on the same axis, so this is a merge that carries an
            // active set between movers instead of a scan per mover.
            if (use_tree_query) {
                if constexpr (kHasStationaryQuery) {
                    auto &tree_hits = scratch.stationary_active;
                    const Vec2 pad{settings.tolerance, settings.tolerance};
                    for (auto &mover : bounds) {
                        tree_hits.clear();
                        const AABB qbox{mover.box.min - pad, mover.box.max + pad};
                        stationary_query(qbox, [&](std::size_t other) {
                            if (other < bodies.size() && !bodies[other].dynamic && !bodies[other].kinematic)
                                tree_hits.push_back(other);
                        });
                        if (tree_hits.size() > 1) {
                            std::sort(tree_hits.begin(), tree_hits.end());
                            tree_hits.erase(std::unique(tree_hits.begin(), tree_hits.end()), tree_hits.end());
                        }
                        for (std::size_t other : tree_hits) {
                            ++stats.stationary_tests;
                            ++stats.bounds_tests;
                            test_pair(std::min(mover.i, other), std::max(mover.i, other));
                        }
                    }
                }
            } else if (!stationary.empty()) {
                if (scratch.stationary_axis != (vertical ? 1 : 0))
                    sort_stationary(vertical);
                if (bounds.size() == 1) {
                    const auto &mover = bounds[0];
                    const float lo = lower(mover.box), hi = upper(mover.box);
                    auto upper_it = std::upper_bound(
                        stationary.begin(), stationary.end(), hi,
                        [&](float value, const auto &entry) { return value < lower(entry.box); });
                    std::size_t k = std::size_t(upper_it - stationary.begin());
                    while (k > 0) {
                        --k;
                        if (stationary_prefix_max[k] < lo)
                            break;
                        if (upper(stationary[k].box) < lo)
                            continue;
                        ++stats.stationary_tests;
                        ++stats.bounds_tests;
                        if (!mover.box.overlaps(stationary[k].box))
                            continue;
                        const std::size_t other = stationary[k].i;
                        if (bodies[other].dynamic || bodies[other].kinematic)
                            continue;
                        test_pair(std::min(mover.i, other), std::max(mover.i, other));
                    }
                } else {
                    auto &active = scratch.stationary_active;
                    active.clear();
                    std::size_t cursor = 0;
                    for (auto &mover : bounds) {
                        const float lo = lower(mover.box), hi = upper(mover.box);
                        for (std::size_t k = 0; k < active.size();) {
                            if (upper(stationary[active[k]].box) < lo) {
                                active[k] = active.back();
                                active.pop_back();
                            } else
                                ++k;
                        }
                        while (cursor < stationary.size() && lower(stationary[cursor].box) <= hi)
                            active.push_back(cursor++);
                        for (std::size_t slot : active) {
                            ++stats.stationary_tests;
                            ++stats.bounds_tests;
                            if (!mover.box.overlaps(stationary[slot].box))
                                continue;
                            const std::size_t other = stationary[slot].i;
                            if (bodies[other].dynamic || bodies[other].kinematic)
                                continue;
                            test_pair(std::min(mover.i, other), std::max(mover.i, other));
                        }
                    }
                }
            }
            if (hits.empty()) {
                // No impact left in this island: give it the rest of the step
                // and move on. Other islands still have their own timeline.
                advance(island, remaining);
                break;
            }
            if (earliest > 0)
                zero_hits.clear();
            advance(island, remaining * earliest);
            remaining *= 1 - earliest;
            // All contacts at this TOI are processed together. Independent bodies
            // never spend each other's budget, even when they share a static floor.
            for (auto &entry : hits) {
                if (entry.hit.fraction > earliest + 1e-6f)
                    continue;
                auto *a = &bodies[entry.i];
                auto *b = &bodies[entry.j];
                const auto *fa = &a->colliders[entry.fi];
                const auto *fb = &b->colliders[entry.fj];
                auto *first = &entry.hit;
                bool exhausted = (a->dynamic && counts[entry.i] >= std::max(0, settings.max_impacts)) ||
                                 (b->dynamic && counts[entry.j] >= std::max(0, settings.max_impacts));
                bool repeat =
                    first->fraction == 0 &&
                    CcdWorkspace::bump_zero_hit(zero_hits, {entry.i, entry.j, entry.fi, entry.fj}) > 4;
                if (exhausted || !first->converged || repeat) {
                    auto reason = !first->converged ? CcdFailure::NonConvergence
                                  : exhausted       ? CcdFailure::ImpactBudget
                                                    : CcdFailure::ZeroTimeRepeat;
                    stats.budget_exhaustions += reason == CcdFailure::ImpactBudget;
                    stats.non_convergences += reason == CcdFailure::NonConvergence;
                    stats.zero_time_repeats += reason == CcdFailure::ZeroTimeRepeat;
                    Vec2 ra = first->point - a->transform->position,
                         rb = first->point - b->transform->position;
                    Vec2 rv = b->linear() + Vec2{-b->angular() * rb.y, b->angular() * rb.x} -
                              a->linear() - Vec2{-a->angular() * ra.y, a->angular() * ra.x};
                    float gap = ccd_detail::separation(*fa->shape, a->sweep(0, *fa).at(0), *fb->shape,
                                                       b->sweep(0, *fb).at(0))
                                    .distance;
                    stats.diagnostics.push_back({reason, entry.i, entry.j, entry.fi, entry.fj,
                                                 dt - remaining, remaining, rv.dot(first->normal),
                                                 a->angular(), b->angular(), gap});
                    stats.limited = true;
                    stats.remaining_time = std::max(stats.remaining_time, remaining);
                    // Freeze only participants for this interval. Other motion is still
                    // swept.
                    a->blocked = a->dynamic || a->kinematic;
                    b->blocked = b->dynamic || b->kinematic;
                    continue;
                }
                a->wake();
                b->wake();
                auto manifold = contact_manifold(*fa->shape, a->sweep(0, *fa).at(0), *fb->shape,
                                                 b->sweep(0, *fb).at(0), first->normal, first->point, 0,
                                                 settings.tolerance * 2);
                if (!manifold.count) {
                    manifold.count = 1;
                    manifold.points[0].point = first->point;
                }
                float accumulated[2]{}, friction_sum[2]{}, target[2]{};
                auto apply_impulse = [&](Vec2 ra, Vec2 rb, Vec2 impulse) {
                    if (a->dynamic && !a->blocked) {
                        *a->velocity -= impulse * a->inverse_mass;
                        *a->angular_velocity -= ra.cross(impulse) * a->inverse_inertia;
                    }
                    if (b->dynamic && !b->blocked) {
                        *b->velocity += impulse * b->inverse_mass;
                        *b->angular_velocity += rb.cross(impulse) * b->inverse_inertia;
                    }
                };
                auto relative = [&](Vec2 ra, Vec2 rb) {
                    return b->linear() + Vec2{-b->angular() * rb.y, b->angular() * rb.x} - a->linear() -
                           Vec2{-a->angular() * ra.y, a->angular() * ra.x};
                };
                const float ma = a->blocked ? 0 : a->inverse_mass,
                            mb = b->blocked ? 0 : b->inverse_mass;
                const float ia = a->blocked ? 0 : a->inverse_inertia,
                            ib = b->blocked ? 0 : b->inverse_inertia;
                const float eff_restitution =
                    entry.restitution >= 0.0f ? entry.restitution
                                              : std::max(fa->restitution, fb->restitution);
                const float eff_friction =
                    entry.friction >= 0.0f ? entry.friction
                                           : std::sqrt(std::max(0.0f, fa->friction * fb->friction));
                for (int k = 0; k < manifold.count; ++k) {
                    Vec2 ra = manifold.points[k].point - a->transform->position,
                         rb = manifold.points[k].point - b->transform->position;
                    float speed = relative(ra, rb).dot(first->normal);
                    target[k] = -speed > std::min(fa->restitution_threshold, fb->restitution_threshold)
                                    ? -eff_restitution * speed
                                    : 0;
                }
                for (int iteration = 0; iteration < 12; ++iteration) {
                    // Coupled normal solve avoids rocking on two-point support faces.
                    if (manifold.count == 2) {
                        Vec2 ra0 = manifold.points[0].point - a->transform->position,
                             rb0 = manifold.points[0].point - b->transform->position;
                        Vec2 ra1 = manifold.points[1].point - a->transform->position,
                             rb1 = manifold.points[1].point - b->transform->position;
                        float a0 = ra0.cross(first->normal), a1 = ra1.cross(first->normal),
                              b0 = rb0.cross(first->normal), b1 = rb1.cross(first->normal);
                        float k00 = ma + mb + ia * a0 * a0 + ib * b0 * b0,
                              k11 = ma + mb + ia * a1 * a1 + ib * b1 * b1,
                              k01 = ma + mb + ia * a0 * a1 + ib * b0 * b1;
                        float det = k00 * k11 - k01 * k01;
                        if (det > 1e-8f) {
                            float v0 = target[0] - relative(ra0, rb0).dot(first->normal),
                                  v1 = target[1] - relative(ra1, rb1).dot(first->normal);
                            float d0 = (k11 * v0 - k01 * v1) / det, d1 = (k00 * v1 - k01 * v0) / det;
                            if (accumulated[0] + d0 >= 0 && accumulated[1] + d1 >= 0) {
                                accumulated[0] += d0;
                                accumulated[1] += d1;
                                apply_impulse(ra0, rb0, first->normal * d0);
                                apply_impulse(ra1, rb1, first->normal * d1);
                            }
                        }
                    }
                    for (int k = 0; k < manifold.count; ++k) {
                        Vec2 ra = manifold.points[k].point - a->transform->position,
                             rb = manifold.points[k].point - b->transform->position;
                        float ca = ra.cross(first->normal), cb = rb.cross(first->normal);
                        float denom = ma + mb + ca * ca * ia + cb * cb * ib;
                        if (denom <= 0)
                            continue;
                        float previous = accumulated[k];
                        accumulated[k] = std::max(
                            0.0f, previous + (target[k] - relative(ra, rb).dot(first->normal)) / denom);
                        apply_impulse(ra, rb, first->normal * (accumulated[k] - previous));
                        Vec2 tangent{-first->normal.y, first->normal.x};
                        ca = ra.cross(tangent);
                        cb = rb.cross(tangent);
                        float limit = accumulated[k] * eff_friction;
                        previous = friction_sum[k];
                        friction_sum[k] =
                            std::clamp(previous - relative(ra, rb).dot(tangent) /
                                                      (ma + mb + ca * ca * ia + cb * cb * ib),
                                       -limit, limit);
                        apply_impulse(ra, rb, tangent * (friction_sum[k] - previous));
                    }
                }
                if (a->dynamic)
                    ++counts[entry.i];
                if (b->dynamic)
                    ++counts[entry.j];
                ++stats.impacts;
                if (ccd_callable_active(impact))
                    impact(*fa, *fb, *first);
            }
        }
    }

    stats.advanced_time = dt;
    return stats;
}
// Two movers only have to be solved on one timeline when CCD looks at the pair
// and one of them can be pushed by it. A kinematic body is prescribed motion and
// absorbs nothing, so although everything it sweeps through has to be in its
// island, the box it knocks aside cannot turn around and change where the
// platform goes; ordinary dynamics are not even tested against each other, so
// only a bullet ties a dynamic body to the rest of the world.
//
// The movers are therefore partitioned on exactly that relation, and the group
// scheduler -- which already owns the stationary index and the sweep-and-prune
// -- solves one island at a time. Without the partition a scene containing a
// single bullet was forced onto one timeline in its entirety, even when the
// bullet was nowhere near anything: the coupled scheduler advances every mover
// to the earliest impact and then rescans all of them, so forty unrelated
// impacts cost forty rescans of every moving body.
inline CcdStatistics advance_continuous_group(std::vector<CcdMotion> &bodies, float dt,
                                              const CcdSettings &settings = {},
                                              const CcdFilter &filter = {},
                                              const CcdImpact &impact = {},
                                              CcdWorkspace *workspace = nullptr,
                                              bool stationary_changed = true,
                                              const CcdIslands &islands = {}) {
    return advance_continuous_group_impl(bodies, dt, settings, filter, impact, workspace,
                                         stationary_changed, islands);
}

template <class Filter, class Impact, class StationaryQuery = std::nullptr_t>
inline CcdStatistics advance_continuous_impl(std::vector<CcdMotion> &bodies, float dt,
                                             const CcdSettings &settings, const Filter &filter,
                                             const Impact &impact, CcdWorkspace *workspace,
                                             bool stationary_changed,
                                             const std::vector<std::uint32_t> *nonstatic_slots = nullptr,
                                             const StationaryQuery &stationary_query = nullptr) {
    std::optional<CcdWorkspace> local;
    auto &scratch = workspace ? *workspace : local.emplace();
    CcdStatistics total;
    if (!std::isfinite(dt) || dt <= 0)
        return total;
    auto &statics = scratch.statics;
    statics.clear();
    auto &sleepers = scratch.sleepers;
    sleepers.clear();
    auto &active = scratch.active;
    active.clear();
    bool hazard = false;            // A mover that can reach geometry which is not.
    bool any_bullet = false;
    bool sleeper_bullet = false;
    bool sleeper_kinematic = false; // Stationary kinematics can still block normal dynamics.
    std::size_t static_count = 0;
    if (nonstatic_slots) {
        static_count = bodies.size() >= nonstatic_slots->size() ? (bodies.size() - nonstatic_slots->size()) : 0;
        for (std::uint32_t idx : *nonstatic_slots) {
            const std::size_t i = idx;
            if (i >= bodies.size()) continue;
            auto &b = bodies[i];
            b.blocked = false;
            if (!b.dynamic && !b.kinematic) {
                if (statics.size() <= 8)
                    statics.push_back(i);
                continue;
            }
            any_bullet |= b.bullet;
            if (b.has_motion()) {
                active.push_back(i);
                hazard |= b.bullet || b.kinematic;
            } else {
                sleepers.push_back(i);
                sleeper_bullet |= b.bullet;
                sleeper_kinematic |= b.kinematic;
            }
        }
        if (static_count > 0 && static_count <= 8) {
            statics.clear();
            for (std::size_t i = 0; i < bodies.size(); ++i)
                if (!bodies[i].dynamic && !bodies[i].kinematic)
                    statics.push_back(i);
        }
    } else {
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            auto &b = bodies[i];
            b.blocked = false;
            if (!b.dynamic && !b.kinematic) {
                statics.push_back(i);
                ++static_count;
                continue;
            }
            any_bullet |= b.bullet;
            if (b.has_motion()) {
                active.push_back(i);
                hazard |= b.bullet || b.kinematic;
            } else {
                sleepers.push_back(i);
                sleeper_bullet |= b.bullet;
                sleeper_kinematic |= b.kinematic;
            }
        }
    }
    if (stationary_changed) scratch.stationary_valid = false;
    if (active.empty()) {
        total.advanced_time = dt;
        return total;
    }
    if (!settings.enabled) {
        for (std::size_t i : active)
            bodies[i].integrate(dt);
        total.advanced_time = dt;
        return total;
    }
    // Fast path when there are no static obstacles, no bullets and no moving
    // or passive kinematics: ordinary dynamic bodies never sweep against each
    // other, so every mover can integrate directly in O(N).
    if (static_count == 0 && !hazard && !sleeper_bullet && !sleeper_kinematic) {
        for (std::size_t i : active)
            bodies[i].integrate(dt);
        total.advanced_time = dt;
        return total;
    }
    // A prescribed kinematic trajectory cannot be deflected by a collision.
    // If all such sweeps are disjoint from every dynamic (including sleepers),
    // ordinary movers can still use the independent static-obstacle islands.
    bool isolated_kinematics = false;
    auto motion_envelope = [&](const CcdMotion &m) {
        float radius = 0;
        for (const auto &f : m.colliders) {
            if (!ccd_detail::supported(*f.shape)) {
                const float infinity = std::numeric_limits<float>::infinity();
                return AABB{{-infinity, -infinity}, {infinity, infinity}};
            }
            radius = std::max(radius, ccd_detail::radius(*f.shape) + f.local.position.length());
        }
        radius += 2 * m.local_center.length() + settings.tolerance;
        const auto start = m.transform->position, end = start + m.linear() * dt;
        return AABB{{std::min(start.x, end.x) - radius, std::min(start.y, end.y) - radius},
                    {std::max(start.x, end.x) + radius, std::max(start.y, end.y) + radius}};
    };
    if ((hazard || sleeper_kinematic) && !any_bullet) {
        AABB kinematics{{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()},
                        {-std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity()}};
        for (const auto &m : bodies) if (m.kinematic) {
            const auto box = motion_envelope(m);
            kinematics.min.x = std::min(kinematics.min.x, box.min.x);
            kinematics.min.y = std::min(kinematics.min.y, box.min.y);
            kinematics.max.x = std::max(kinematics.max.x, box.max.x);
            kinematics.max.y = std::max(kinematics.max.y, box.max.y);
        }
        isolated_kinematics = std::none_of(bodies.begin(), bodies.end(), [&](const CcdMotion &m) {
            return m.dynamic && motion_envelope(m).overlaps(kinematics);
        });
    }
    // Ordinary dynamics only sweep against obstacles. Without bullets or
    // kinematics each mover is already a complete TOI island. In small
    // obstacle sets, also reject isolated primitive movers before building
    // any fixture sweeps. This remains exact even for a very thin wall.
    if ((!hazard && !sleeper_bullet && !sleeper_kinematic) || isolated_kinematics) {
        auto &ids = scratch.body_island;
        if (ids.size() != bodies.size())
            ids.assign(bodies.size(), CcdIslands::kSkipIsland);
        std::array<AABB, 8> obstacles;
        std::size_t used = 0;
        bool small_set = static_count <= obstacles.size();
        if (small_set) {
            for (auto i : statics) {
                const auto &fixed = bodies[i];
                for (const auto &f : fixed.colliders) {
                    if (used == obstacles.size()) { small_set = false; break; }
                    obstacles[used++] = compute_aabb(*f.shape, fixed.sweep(0, f).at(0));
                }
                if (!small_set) break;
            }
        }
        std::size_t islands = 0;
        for (auto i : active) {
            const auto &m = bodies[i];
            if (m.kinematic) {
                bodies[i].integrate(dt);
                continue;
            }
            if (small_set && m.colliders.size() == 1 && m.local_center == Vec2{} &&
                m.colliders[0].local.position == Vec2{}) {
                const auto &shape = *m.colliders[0].shape;
                float radius = -1;
                if (const auto *c = std::get_if<Circle>(&shape)) radius = c->radius;
                if (const auto *b = std::get_if<Box>(&shape))
                    radius = b->half_extents.x + b->half_extents.y;
                if (radius >= 0) {
                    radius += settings.tolerance;
                    const Vec2 start = m.transform->position, end = start + m.linear() * dt;
                    const AABB sweep{{std::min(start.x, end.x) - radius, std::min(start.y, end.y) - radius},
                                     {std::max(start.x, end.x) + radius, std::max(start.y, end.y) + radius}};
                    if (std::none_of(obstacles.begin(), obstacles.begin() + used,
                                     [&](const AABB &box) { return box.overlaps(sweep); })) {
                        bodies[i].integrate(dt);
                        continue;
                    }
                }
            }
            ids[i] = islands++;
        }
        if (islands)
            total = advance_continuous_group_impl(bodies, dt, settings, filter, impact, &scratch,
                                                  stationary_changed, CcdIslands{ids.data(), islands, false},
                                                  nonstatic_slots, stationary_query);
        for (auto i : active)
            ids[i] = CcdIslands::kSkipIsland;
        total.advanced_time = dt;
        return total;
    }
    // Swept bound of every mover over the whole step. A mover with no geometry
    // gets an inverted box: it cannot interact with anything, but it still has
    // to be carried by a group so that its motion is integrated.
    auto &bounds = scratch.island_bounds;
    bounds.clear();
    auto compute_swept_body = [&](std::size_t i) -> AABB {
        auto &x = bodies[i];
        AABB total_box{};
        bool initialized = false;
        for (auto &f : x.colliders) {
            auto sweep = x.sweep(dt, f);
            const float reach = x.local_center.length();
            const bool turning = std::abs(sweep.end.angle - sweep.start.angle) >= 1e-8f;
            auto part = turning ? ccd_detail::swept_bounds(*f.shape, sweep)
                                : compute_aabb(*f.shape, sweep.at(0));
            part.min -= Vec2{reach, reach};
            part.max += Vec2{reach, reach};
            if (!turning) {
                auto end = compute_aabb(*f.shape, sweep.at(1));
                part.min.x = std::min(part.min.x, end.min.x);
                part.min.y = std::min(part.min.y, end.min.y);
                part.max.x = std::max(part.max.x, end.max.x);
                part.max.y = std::max(part.max.y, end.max.y);
            }
            if (!initialized) {
                total_box = part;
                initialized = true;
            } else {
                total_box.min.x = std::min(total_box.min.x, part.min.x);
                total_box.min.y = std::min(total_box.min.y, part.min.y);
                total_box.max.x = std::max(total_box.max.x, part.max.x);
                total_box.max.y = std::max(total_box.max.y, part.max.y);
            }
        }
        if (!initialized)
            total_box = {{std::numeric_limits<float>::infinity(),
                          std::numeric_limits<float>::infinity()},
                         {-std::numeric_limits<float>::infinity(),
                          -std::numeric_limits<float>::infinity()}};
        return total_box;
    };
    // When there are no static obstacles and no passive bullets/kinematics,
    // plain non-bullet dynamics can only collide with active bullets/kinematics.
    // Any non-bullet dynamic whose swept AABB stays clear of that hazard union
    // can be integrated immediately and skipped by sorting/partitioning.
    // A reachable sleeper switches to the unpartitioned solve below. In that
    // case no mover may have been integrated ahead of the fallback.
    if (statics.empty() && sleepers.empty()) {
        AABB hazard_union{};
        bool has_hazard_box = false;
        for (std::size_t i : active) {
            if (!bodies[i].bullet && !bodies[i].kinematic)
                continue;
            const AABB box = compute_swept_body(i);
            bounds.push_back({i, box});
            if (box.min.x <= box.max.x) {
                if (!has_hazard_box) {
                    hazard_union = box;
                    has_hazard_box = true;
                } else {
                    hazard_union.min.x = std::min(hazard_union.min.x, box.min.x);
                    hazard_union.min.y = std::min(hazard_union.min.y, box.min.y);
                    hazard_union.max.x = std::max(hazard_union.max.x, box.max.x);
                    hazard_union.max.y = std::max(hazard_union.max.y, box.max.y);
                }
            }
        }
        for (std::size_t i : active) {
            if (bodies[i].bullet || bodies[i].kinematic)
                continue;
            if (!has_hazard_box) {
                bodies[i].integrate(dt);
                continue;
            }
            const AABB box = compute_swept_body(i);
            if (!(box.min.x <= box.max.x) || !box.overlaps(hazard_union)) {
                bodies[i].integrate(dt);
                continue;
            }
            bounds.push_back({i, box});
        }
        if (bounds.empty()) {
            total.advanced_time = dt;
            return total;
        }
    } else {
        for (std::size_t i : active)
            bounds.push_back({i, compute_swept_body(i)});
    }
    const std::size_t movers = bounds.size();
    auto &parent = scratch.island_parent;
    parent.resize(movers);
    for (std::size_t k = 0; k < movers; ++k)
        parent[k] = k;
    auto find = [&](std::size_t k) {
        while (parent[k] != k) {
            parent[k] = parent[parent[k]];
            k = parent[k];
        }
        return k;
    };
    // Which movers are worth unioning at all. Sweep and prune rather than the
    // full pair product: a cloud of free-falling debris is a mover list of
    // thousands whose bounds are mutually disjoint, and it must stay linear.
    auto &order = scratch.island_order;
    order.resize(movers);
    for (std::size_t k = 0; k < movers; ++k)
        order[k] = k;
    Vec2 low{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()};
    Vec2 high{-low.x, -low.y};
    for (auto &entry : bounds) {
        if (!(entry.box.min.x <= entry.box.max.x)) // Inverted: no geometry.
            continue;
        Vec2 center = (entry.box.min + entry.box.max) * .5f;
        low.x = std::min(low.x, center.x);
        low.y = std::min(low.y, center.y);
        high.x = std::max(high.x, center.x);
        high.y = std::max(high.y, center.y);
    }
    const bool vertical = high.y - low.y > high.x - low.x;
    auto lower_edge = [&](const AABB &b) { return vertical ? b.min.y : b.min.x; };
    auto upper_edge = [&](const AABB &b) { return vertical ? b.max.y : b.max.x; };
    if (movers > 1) {
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return lower_edge(bounds[a].box) == lower_edge(bounds[b].box)
                       ? a < b
                       : lower_edge(bounds[a].box) < lower_edge(bounds[b].box);
        });
    }
    // A sleeping or zero-velocity body can still be reached -- and the impulse
    // that wakes it will throw it somewhere this partition does not describe --
    // so the partition is only taken while no mover can touch one.
    if (!sleepers.empty() && (hazard || sleeper_bullet || sleeper_kinematic)) {
        bool reachable = false;
        if (movers <= 8) {
            AABB active_union{};
            bool has_union = false;
            for (const auto &entry : bounds) {
                if (!(entry.box.min.x <= entry.box.max.x))
                    continue;
                const auto &mover = bodies[entry.i];
                if (!mover.bullet && !mover.kinematic && !sleeper_bullet && !sleeper_kinematic)
                    continue;
                if (!has_union) {
                    active_union = entry.box;
                    has_union = true;
                } else {
                    active_union.min.x = std::min(active_union.min.x, entry.box.min.x);
                    active_union.min.y = std::min(active_union.min.y, entry.box.min.y);
                    active_union.max.x = std::max(active_union.max.x, entry.box.max.x);
                    active_union.max.y = std::max(active_union.max.y, entry.box.max.y);
                }
            }
            if (has_union) {
                for (std::size_t i : sleepers) {
                    auto &x = bodies[i];
                    if (!hazard && !x.bullet && !x.kinematic)
                        continue;
                    AABB box{};
                    bool initialized = false;
                    for (auto &f : x.colliders) {
                        const Transform t = f.local.position.x == 0 && f.local.position.y == 0 &&
                                                    f.local.angle == 0
                                                ? *x.transform
                                                : x.sweep(0.0f, f).at(0);
                        auto part = compute_aabb(*f.shape, t);
                        if (!initialized) {
                            box = part;
                            initialized = true;
                        } else {
                            box.min.x = std::min(box.min.x, part.min.x);
                            box.min.y = std::min(box.min.y, part.min.y);
                            box.max.x = std::max(box.max.x, part.max.x);
                            box.max.y = std::max(box.max.y, part.max.y);
                        }
                    }
                    if (!initialized || !active_union.overlaps(box))
                        continue;
                    for (const auto &entry : bounds) {
                        const auto &mover = bodies[entry.i];
                        if (mover.dynamic && !mover.bullet && !x.bullet && !x.kinematic)
                            continue;
                        if (entry.box.overlaps(box)) {
                            reachable = true;
                            break;
                        }
                    }
                    if (reachable)
                        break;
                }
            }
        } else {
            auto &sleep_bounds = scratch.sleeper_bounds;
            sleep_bounds.clear();
            for (std::size_t i : sleepers) {
                auto &x = bodies[i];
                if (!hazard && !x.bullet && !x.kinematic)
                    continue;
                AABB box{};
                bool initialized = false;
                for (auto &f : x.colliders) {
                    const Transform t = f.local.position.x == 0 && f.local.position.y == 0 &&
                                                f.local.angle == 0
                                            ? *x.transform
                                            : x.sweep(0.0f, f).at(0);
                    auto part = compute_aabb(*f.shape, t);
                    if (!initialized) {
                        box = part;
                        initialized = true;
                    } else {
                        box.min.x = std::min(box.min.x, part.min.x);
                        box.min.y = std::min(box.min.y, part.min.y);
                        box.max.x = std::max(box.max.x, part.max.x);
                        box.max.y = std::max(box.max.y, part.max.y);
                    }
                }
                if (initialized)
                    sleep_bounds.push_back({i, box});
            }
            std::sort(sleep_bounds.begin(), sleep_bounds.end(), [&](auto &a, auto &b) {
                return lower_edge(a.box) == lower_edge(b.box) ? a.i < b.i
                                                              : lower_edge(a.box) < lower_edge(b.box);
            });
            auto &sleep_line = scratch.sleeper_line;
            sleep_line.clear();
            std::size_t cursor = 0;
            for (std::size_t oi = 0; oi < movers && !reachable; ++oi) {
                const std::size_t k = order[oi];
                const float begin = lower_edge(bounds[k].box), end = upper_edge(bounds[k].box);
                for (std::size_t s = 0; s < sleep_line.size();) {
                    if (upper_edge(sleep_bounds[sleep_line[s]].box) < begin) {
                        sleep_line[s] = sleep_line.back();
                        sleep_line.pop_back();
                    } else
                        ++s;
                }
                while (cursor < sleep_bounds.size() && lower_edge(sleep_bounds[cursor].box) <= end)
                    sleep_line.push_back(cursor++);
                auto &mover = bodies[bounds[k].i];
                for (std::size_t s : sleep_line) {
                    auto &sleeping = bodies[sleep_bounds[s].i];
                    if (mover.dynamic && !mover.bullet && !sleeping.bullet && !sleeping.kinematic)
                        continue;
                    if (bounds[k].box.overlaps(sleep_bounds[s].box)) {
                        reachable = true;
                        break;
                    }
                }
            }
        }
        if (reachable)
            return advance_continuous_group_impl(bodies, dt, settings, filter, impact, &scratch,
                                                 stationary_changed, CcdIslands{},
                                                 nonstatic_slots, stationary_query);
    }
    auto &line = scratch.island_line;
    line.clear();
    for (std::size_t oi = 0; oi < movers; ++oi) {
        const std::size_t k = order[oi];
        const float begin = lower_edge(bounds[k].box);
        for (std::size_t s = 0; s < line.size();) {
            if (upper_edge(bounds[line[s]].box) < begin) {
                line[s] = line.back();
                line.pop_back();
            } else
                ++s;
        }
        auto &x = bodies[bounds[k].i];
        for (std::size_t m : line) {
            auto &y = bodies[bounds[m].i];
            if (x.dynamic && y.dynamic && !x.bullet && !y.bullet)
                continue;
            if (!x.dynamic && !y.dynamic)
                continue;
            if (!bounds[k].box.overlaps(bounds[m].box))
                continue;
            const std::size_t ra = find(k), rb = find(m);
            if (ra != rb)
                parent[ra] = rb;
        }
        line.push_back(k);
    }
    auto &island_of = scratch.island_of;
    island_of.assign(movers, movers);
    auto &root_id = scratch.island_root;
    root_id.assign(movers, movers);
    auto &root_size = scratch.island_size;
    root_size.assign(movers, 0);
    for (std::size_t k = 0; k < movers; ++k)
        ++root_size[find(k)];
    // Precompute/reuse the stationary bounding box envelope so completely isolated
    // single-mover islands (e.g. bullets flying in open space) integrate directly
    // without populating per-island sweep workspaces.
    AABB stat_union{{std::numeric_limits<float>::infinity(), std::numeric_limits<float>::infinity()},
                    {-std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity()}};
    bool has_statics = false;
    if (static_count > 0) {
        has_statics = true;
        if (scratch.stationary_valid) {
            stat_union = scratch.stationary_total;
        } else if (!statics.empty()) {
            for (std::size_t si : statics) {
                const auto &s = bodies[si];
                for (const auto &f : s.colliders) {
                    const AABB sb = compute_aabb(*f.shape, s.sweep(0.0f, f).at(0));
                    stat_union.min.x = std::min(stat_union.min.x, sb.min.x);
                    stat_union.min.y = std::min(stat_union.min.y, sb.min.y);
                    stat_union.max.x = std::max(stat_union.max.x, sb.max.x);
                    stat_union.max.y = std::max(stat_union.max.y, sb.max.y);
                }
            }
            has_statics = stat_union.min.x <= stat_union.max.x;
        } else {
            const float inf = std::numeric_limits<float>::infinity();
            stat_union = {{-inf, -inf}, {inf, inf}};
        }
    }
    std::size_t islands = 0;
    auto &body_island = scratch.body_island;
    if (body_island.size() != bodies.size())
        body_island.assign(bodies.size(), CcdIslands::kSkipIsland);
    for (std::size_t k = 0; k < movers; ++k) {
        const std::size_t r = find(k);
        if (root_size[r] == 1 && (!has_statics || !bounds[k].box.overlaps(stat_union))) {
            bodies[bounds[k].i].integrate(dt);
            continue;
        }
        if (root_id[r] == movers)
            root_id[r] = islands++;
        island_of[k] = root_id[r];
        body_island[bounds[k].i] = island_of[k];
    }
    if (islands == 0) {
        for (std::size_t k = 0; k < movers; ++k)
            body_island[bounds[k].i] = CcdIslands::kSkipIsland;
        total.advanced_time = dt;
        return total;
    }
    total = advance_continuous_group_impl(bodies, dt, settings, filter, impact, &scratch,
                                          stationary_changed,
                                          CcdIslands{body_island.data(), islands, vertical},
                                          nonstatic_slots, stationary_query);
    for (std::size_t k = 0; k < movers; ++k)
        body_island[bounds[k].i] = CcdIslands::kSkipIsland;
    total.advanced_time = dt;
    return total;
}

inline CcdStatistics advance_continuous(std::vector<CcdMotion> &bodies, float dt,
                                        const CcdSettings &settings = {},
                                        const CcdFilter &filter = {}, const CcdImpact &impact = {},
                                        CcdWorkspace *workspace = nullptr,
                                        bool stationary_changed = true) {
    return advance_continuous_impl(bodies, dt, settings, filter, impact, workspace,
                                   stationary_changed);
}
} // namespace butter::physics2d
