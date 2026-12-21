#pragma once

#include "butter/physics2d/shapes.h"
#include <limits>
#include <optional>

namespace butter::physics2d {

struct RaycastHit {
    std::size_t body_index{0};
    Vec2 point{};
    Vec2 normal{};
    float distance{0};
};

struct ShapeCastHit {
    std::size_t body_index{0};
    Vec2 point{};
    Vec2 normal{};
    float fraction{0};
};

struct ClosestPointHit {
    std::size_t body_index{0};
    Vec2 point{};
    Vec2 normal{};
    float distance{0};
    bool inside{false};
};

inline Vec2 closest_point_on_segment(Vec2 p, Vec2 a, Vec2 b) {
    const Vec2 ab = b - a;
    const float len_sq = ab.length_squared();
    if (len_sq <= 1e-12f)
        return a;
    const float t = std::clamp((p - a).dot(ab) / len_sq, 0.0f, 1.0f);
    return a + ab * t;
}

inline ClosestPointHit closest_point_on_shape(Vec2 query, const Shape &shape,
                                              const Transform &transform,
                                              std::size_t index = 0) {
    const Rot rot(transform.angle);
    const Rot inv = inverse(rot);
    const Vec2 local_q = rotate(query - transform.position, inv);

    if (const auto *circle = std::get_if<Circle>(&shape)) {
        const float dist = local_q.length();
        if (dist <= circle->radius) {
            const Vec2 n = dist > 1e-6f ? rotate(local_q / dist, rot) : Vec2{0, 1};
            return ClosestPointHit{index, query, n, 0.0f, true};
        }
        const Vec2 n_local = local_q / dist;
        const Vec2 world_n = rotate(n_local, rot);
        return ClosestPointHit{index, transform.position + world_n * circle->radius, world_n,
                               dist - circle->radius, false};
    }
    if (const auto *box = std::get_if<Box>(&shape)) {
        const float hx = box->half_extents.x, hy = box->half_extents.y;
        const Vec2 clamped{std::clamp(local_q.x, -hx, hx), std::clamp(local_q.y, -hy, hy)};
        const Vec2 diff = local_q - clamped;
        const float d = diff.length();
        if (d > 1e-7f) {
            const Vec2 world_pt = transform.position + rotate(clamped, rot);
            const Vec2 world_n = rotate(diff / d, rot);
            return ClosestPointHit{index, world_pt, world_n, d, false};
        }
        // Inside box: report distance 0, inside = true, normal along nearest face.
        const float dx = hx - std::abs(local_q.x);
        const float dy = hy - std::abs(local_q.y);
        const Vec2 n_local = dx < dy ? Vec2{local_q.x >= 0 ? 1.0f : -1.0f, 0.0f}
                                     : Vec2{0.0f, local_q.y >= 0 ? 1.0f : -1.0f};
        return ClosestPointHit{index, query, rotate(n_local, rot), 0.0f, true};
    }
    if (const auto *cap = std::get_if<Capsule>(&shape)) {
        const Vec2 seg_pt{0.0f, std::clamp(local_q.y, -cap->half_length, cap->half_length)};
        const Vec2 diff = local_q - seg_pt;
        const float dist = diff.length();
        if (dist <= cap->radius) {
            const Vec2 n = dist > 1e-6f ? rotate(diff / dist, rot) : Vec2{1, 0};
            return ClosestPointHit{index, query, n, 0.0f, true};
        }
        const Vec2 n_local = diff / dist;
        const Vec2 world_n = rotate(n_local, rot);
        const Vec2 world_pt = transform.position + rotate(seg_pt + n_local * cap->radius, rot);
        return ClosestPointHit{index, world_pt, world_n, dist - cap->radius, false};
    }
    auto closest_convex = [&](const std::vector<Vec2> &verts) -> ClosestPointHit {
        if (verts.empty())
            return ClosestPointHit{index, transform.position, {0, 1}, local_q.length(), false};
        bool inside = verts.size() >= 3;
        float best_sq = std::numeric_limits<float>::max();
        Vec2 best_local = verts[0];
        Vec2 best_edge_n{0, 1};
        for (std::size_t i = 0; i < verts.size(); ++i) {
            const Vec2 a = verts[i];
            const Vec2 b = verts[(i + 1) % verts.size()];
            const Vec2 e = b - a;
            // Outward normal for CCW polygon
            const Vec2 out_n = Vec2{e.y, -e.x}.normalized();
            if ((local_q - a).dot(out_n) > 0.0f)
                inside = false;
            const Vec2 cp = closest_point_on_segment(local_q, a, b);
            const float dsq = (local_q - cp).length_squared();
            if (dsq < best_sq) {
                best_sq = dsq;
                best_local = cp;
                best_edge_n = out_n;
            }
        }
        if (inside)
            return ClosestPointHit{index, query, rotate(best_edge_n, rot), 0.0f, true};
        const float d = std::sqrt(best_sq);
        const Vec2 n_local = d > 1e-6f ? (local_q - best_local) / d : best_edge_n;
        return ClosestPointHit{index, transform.position + rotate(best_local, rot),
                               rotate(n_local, rot), d, false};
    };
    if (const auto *poly = std::get_if<Polygon>(&shape))
        return closest_convex(poly->vertices);
    if (const auto *mesh = std::get_if<Mesh>(&shape)) {
        ClosestPointHit best{index, transform.position, {0, 1},
                             std::numeric_limits<float>::max(), false};
        for (const auto &tri : mesh->triangles) {
            const auto hit = closest_convex(tri.vertices);
            if (hit.inside)
                return hit;
            if (hit.distance < best.distance)
                best = hit;
        }
        return best;
    }
    return ClosestPointHit{index, transform.position, {0, 1}, local_q.length(), false};
}

inline std::optional<RaycastHit> ray_aabb(Vec2 origin, Vec2 direction, float max_distance,
                                          const AABB &box, std::size_t index) {
    float tmin = 0, tmax = max_distance;
    Vec2 normal{};
    for (int axis = 0; axis < 2; ++axis) {
        const float o = origin[axis], d = direction[axis], lo = box.min[axis], hi = box.max[axis];
        if (std::abs(d) < 1.0e-8f) {
            if (o < lo || o > hi)
                return std::nullopt;
            continue;
        }
        float t1 = (lo - o) / d, t2 = (hi - o) / d;
        Vec2 n1{}, n2{};
        n1[axis] = -1;
        n2[axis] = 1;
        if (t1 > t2) {
            std::swap(t1, t2);
            std::swap(n1, n2);
        }
        if (t1 > tmin) {
            tmin = t1;
            normal = n1;
        }
        tmax = std::min(tmax, t2);
        if (tmin > tmax)
            return std::nullopt;
    }
    if (tmax < 0)
        return std::nullopt;
    const float distance = std::max(0.0f, tmin);
    return RaycastHit{index, origin + direction * distance, normal, distance};
}

// Exact circle/box raycast for an already-normalized unit direction
// with precomputed reciprocal direction (avoids per-box divisions on axis-aligned boxes).
// Rays starting inside a shape are ignored.
inline std::optional<RaycastHit> ray_shape_unit_fast(Vec2 origin, Vec2 direction, float inv_x,
                                                     float inv_y, bool parallel_x, bool parallel_y,
                                                     float max_distance, const Shape &shape,
                                                     const Transform &transform,
                                                     std::size_t index = 0) {
    if (const auto *box = std::get_if<Box>(&shape)) {
        const float hx = box->half_extents.x, hy = box->half_extents.y;
        Vec2 lo_o = origin - transform.position;
        const bool rotated = transform.angle != 0.0f;
        if (!rotated) {
            if (std::abs(lo_o.x) <= hx && std::abs(lo_o.y) <= hy)
                return std::nullopt;
            float tmin = 0.0f, tmax = max_distance;
            Vec2 local_n{};
            if (parallel_x) {
                if (std::abs(lo_o.x) > hx)
                    return std::nullopt;
            } else {
                float t1 = (-hx - lo_o.x) * inv_x;
                float t2 = (hx - lo_o.x) * inv_x;
                float nx = -1.0f;
                if (t1 > t2) {
                    std::swap(t1, t2);
                    nx = 1.0f;
                }
                if (t1 >= tmin) {
                    tmin = t1;
                    local_n = {nx, 0.0f};
                }
                tmax = std::min(tmax, t2);
                if (tmin > tmax)
                    return std::nullopt;
            }
            if (parallel_y) {
                if (std::abs(lo_o.y) > hy)
                    return std::nullopt;
            } else {
                float t1 = (-hy - lo_o.y) * inv_y;
                float t2 = (hy - lo_o.y) * inv_y;
                float ny = -1.0f;
                if (t1 > t2) {
                    std::swap(t1, t2);
                    ny = 1.0f;
                }
                if (t1 >= tmin) {
                    tmin = t1;
                    local_n = {0.0f, ny};
                }
                tmax = std::min(tmax, t2);
                if (tmin > tmax)
                    return std::nullopt;
            }
            if (tmin < 0.0f || tmin > max_distance)
                return std::nullopt;
            return RaycastHit{index, origin + direction * tmin, local_n, tmin};
        }
        const Rot rot(transform.angle);
        lo_o = {lo_o.x * rot.c + lo_o.y * rot.s, -lo_o.x * rot.s + lo_o.y * rot.c};
        const Vec2 lo_d{direction.x * rot.c + direction.y * rot.s,
                        -direction.x * rot.s + direction.y * rot.c};
        if (std::abs(lo_o.x) <= hx && std::abs(lo_o.y) <= hy)
            return std::nullopt;
        float tmin = 0.0f, tmax = max_distance;
        Vec2 local_n{};
        if (std::abs(lo_d.x) < 1.0e-8f) {
            if (std::abs(lo_o.x) > hx)
                return std::nullopt;
        } else {
            const float lx = 1.0f / lo_d.x;
            float t1 = (-hx - lo_o.x) * lx;
            float t2 = (hx - lo_o.x) * lx;
            float nx = -1.0f;
            if (t1 > t2) {
                std::swap(t1, t2);
                nx = 1.0f;
            }
            if (t1 >= tmin) {
                tmin = t1;
                local_n = {nx, 0.0f};
            }
            tmax = std::min(tmax, t2);
            if (tmin > tmax)
                return std::nullopt;
        }
        if (std::abs(lo_d.y) < 1.0e-8f) {
            if (std::abs(lo_o.y) > hy)
                return std::nullopt;
        } else {
            const float ly = 1.0f / lo_d.y;
            float t1 = (-hy - lo_o.y) * ly;
            float t2 = (hy - lo_o.y) * ly;
            float ny = -1.0f;
            if (t1 > t2) {
                std::swap(t1, t2);
                ny = 1.0f;
            }
            if (t1 >= tmin) {
                tmin = t1;
                local_n = {0.0f, ny};
            }
            tmax = std::min(tmax, t2);
            if (tmin > tmax)
                return std::nullopt;
        }
        if (tmin < 0.0f || tmin > max_distance)
            return std::nullopt;
        return RaycastHit{index, origin + direction * tmin, rotate(local_n, rot), tmin};
    }
    if (const auto *circle = std::get_if<Circle>(&shape)) {
        const Vec2 offset = origin - transform.position;
        const float r2 = circle->radius * circle->radius;
        if (offset.length_squared() < r2)
            return std::nullopt;
        const float b = offset.dot(direction);
        if (b > 0.0f)
            return std::nullopt;
        const Vec2 perp = offset - direction * b;
        const float disc = r2 - perp.length_squared();
        if (disc < 0.0f)
            return std::nullopt;
        const float distance = -b - std::sqrt(disc);
        if (distance < 0.0f || distance > max_distance)
            return std::nullopt;
        const Vec2 point = origin + direction * distance;
        return RaycastHit{index, point, (point - transform.position).normalized(), distance};
    }
    return std::nullopt;
}

// Exact circle/box/convex raycast for an already-normalized unit direction.
// Rays starting inside a shape are ignored.
inline std::optional<RaycastHit> ray_shape_unit(Vec2 origin, Vec2 direction, float max_distance,
                                                const Shape &shape, const Transform &transform,
                                                std::size_t index = 0) {
    if (std::holds_alternative<Box>(shape) || std::holds_alternative<Circle>(shape)) {
        const bool px = std::abs(direction.x) < 1.0e-8f;
        const bool py = std::abs(direction.y) < 1.0e-8f;
        return ray_shape_unit_fast(origin, direction, px ? 0.0f : 1.0f / direction.x,
                                   py ? 0.0f : 1.0f / direction.y, px, py, max_distance, shape,
                                   transform, index);
    }
    if (const auto *capsule = std::get_if<Capsule>(&shape)) {
        // Exact, and the reason it has to be spelled out: the shape fallback
        // below is a convex polygon raycast, and a capsule's outline as a vertex
        // list is an *inscribed* eighteen-gon. A ray grazing the round end would
        // then miss a capsule it geometrically hits, and the ray query would
        // disagree with the discrete test about the same shape.
        //
        // A capsule is the set of points within `radius` of the segment, so the
        // surface is two caps and a barrel. Solving all three exactly and taking
        // the nearest accepted root is the whole algorithm; the caps only own a
        // hit that lands on their own side of the segment, and the barrel only
        // owns one that lands between the two caps.
        const CapsuleSegment segment = capsule_segment(*capsule, transform);
        const Vec2 edge = segment.b - segment.a;
        const float length2 = edge.length_squared();
        const float radius = capsule->radius;
        // Rays that begin inside a shape are ignored, exactly as for a circle.
        if ((origin - closest_on_segment(origin, segment.a, segment.b)).length_squared() <
            radius * radius)
            return std::nullopt;
        float best = max_distance + 1;
        auto consider = [&](float t) {
            if (t >= 0 && t <= max_distance)
                best = std::min(best, t);
        };
        auto cap = [&](Vec2 center, bool upper) {
            const Vec2 offset = origin - center;
            const float b = offset.dot(direction);
            if (b > 0.0f)
                return;
            const Vec2 perp = offset - direction * b;
            const float disc = radius * radius - perp.length_squared();
            if (disc < 0.0f)
                return;
            const float t = -b - std::sqrt(disc);
            if (t < 0.0f || t > max_distance)
                return;
            const float along = (origin + direction * t - segment.a).dot(edge);
            if (upper ? along >= length2 : along <= 0.0f)
                consider(t);
        };
        cap(segment.a, false);
        cap(segment.b, true);
        // Barrel: the ray against the infinite cylinder, then discard any root
        // that lies outside the segment's own span. |direction| is one, so the
        // quadratic is a*t^2 + 2*b*t + c with the coefficients below.
        if (length2 > 1.0e-12f) {
            const Vec2 w = origin - segment.a;
            const float dw = direction.dot(edge), ew = w.dot(edge);
            const float a = length2 - dw * dw;
            if (a > 1.0e-12f) {
                const float b = length2 * w.dot(direction) - dw * ew;
                const float c = length2 * w.length_squared() - ew * ew - length2 * radius * radius;
                const float disc = b * b - a * c;
                if (disc >= 0) {
                    const float t = (-b - std::sqrt(disc)) / a;
                    if (t >= 0 && t <= max_distance) {
                        const float along = ew + dw * t;
                        if (along >= 0 && along <= length2)
                            consider(t);
                    }
                }
            }
        }
        if (best > max_distance)
            return std::nullopt;
        const Vec2 point = origin + direction * best;
        const Vec2 closest = closest_on_segment(point, segment.a, segment.b);
        const Vec2 outward = point - closest;
        const Vec2 normal =
            outward.length_squared() > 1.0e-12f
                ? outward.normalized()
                : (length2 > 1.0e-12f ? (segment.a - segment.b).normalized() : Vec2{0, 1});
        return RaycastHit{index, point, normal, best};
    }
    if (const auto *mesh = std::get_if<Mesh>(&shape)) {
        std::optional<RaycastHit> best;
        for (const auto &triangle : mesh->triangles)
            if (auto hit = ray_shape_unit(origin, direction, max_distance, Shape{triangle},
                                          transform, index))
                if (!best || hit->distance < best->distance)
                    best = hit;
        return best;
    }
    // Stack geometry: a heap-allocated world vertex array would dominate the
    // cost of a box/polygon raycast.
    const shape_detail::WorldVertices storage(shape, transform);
    const auto vertices = storage.view();
    if (vertices.size() < 3)
        return std::nullopt;
    float area = 0;
    for (std::size_t i = 0; i < vertices.size(); ++i)
        area += vertices[i].cross(vertices[(i + 1) % vertices.size()]);
    float lower = 0, upper = max_distance;
    Vec2 normal{};
    bool inside = true;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const Vec2 edge = vertices[(i + 1) % vertices.size()] - vertices[i];
        const Vec2 n = (area >= 0 ? Vec2{edge.y, -edge.x} : Vec2{-edge.y, edge.x}).normalized();
        const float separation = n.dot(origin - vertices[i]);
        if (separation > 0)
            inside = false;
        const float denom = n.dot(direction);
        if (std::abs(denom) < 1.0e-8f) {
            if (separation > 0)
                return std::nullopt;
            continue;
        }
        const float t = -separation / denom;
        if (denom < 0 && t >= lower) {
            lower = t;
            normal = n;
        }
        if (denom > 0)
            upper = std::min(upper, t);
        if (lower > upper)
            return std::nullopt;
    }
    if (inside || lower < 0 || lower > max_distance)
        return std::nullopt;
    return RaycastHit{index, origin + direction * lower, normal, lower};
}

// Exact circle/box/convex raycast. Rays starting inside a shape are ignored.
inline std::optional<RaycastHit> ray_shape(Vec2 origin, Vec2 direction, float max_distance,
                                           const Shape &shape, const Transform &transform,
                                           std::size_t index = 0) {
    direction = direction.normalized();
    if (direction.length_squared() == 0 || max_distance < 0)
        return std::nullopt;
    return ray_shape_unit(origin, direction, max_distance, shape, transform, index);
}

} // namespace butter::physics2d
