#pragma once

#include "butter/physics3d/shapes.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>

namespace butter::physics3d {

struct RaycastHit {
    std::size_t body_index{0};
    Vec3 point{};
    Vec3 normal{};
    float distance{0.0f};
};

struct ShapeCastHit {
    std::size_t body_index{0};
    Vec3 point{};
    Vec3 normal{};
    float fraction{0.0f};
};

struct ClosestPointHit {
    std::size_t body_index{0};
    Vec3 point{};
    Vec3 normal{};
    float distance{0.0f};
    bool inside{false};
};

inline std::optional<RaycastHit> ray_aabb(Vec3 origin, Vec3 direction, float max_distance,
                                          const AABB &box, std::size_t index = 0) {
    float tmin = 0.0f;
    float tmax = max_distance;
    Vec3 normal{};
    for (int axis = 0; axis < 3; ++axis) {
        const float o = origin[static_cast<std::size_t>(axis)];
        const float d = direction[static_cast<std::size_t>(axis)];
        const float lo = box.min[static_cast<std::size_t>(axis)];
        const float hi = box.max[static_cast<std::size_t>(axis)];
        if (std::abs(d) < 1.0e-8f) {
            if (o < lo || o > hi)
                return std::nullopt;
            continue;
        }
        float t1 = (lo - o) / d;
        float t2 = (hi - o) / d;
        Vec3 n1{}, n2{};
        n1[static_cast<std::size_t>(axis)] = -1.0f;
        n2[static_cast<std::size_t>(axis)] = 1.0f;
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
    if (tmax < 0.0f)
        return std::nullopt;
    const float dist = std::max(0.0f, tmin);
    return RaycastHit{index, origin + direction * dist, normal, dist};
}

namespace query_detail {

inline bool ray_triangle(const Vec3 &origin, const Vec3 &dir,
                         const Vec3 &v0, const Vec3 &v1, const Vec3 &v2,
                         float max_t, float &out_t, Vec3 &out_n) {
    const Vec3 e1 = v1 - v0;
    const Vec3 e2 = v2 - v0;
    const Vec3 h = dir.cross(e2);
    const float a = e1.dot(h);
    if (std::abs(a) < 1.0e-8f)
        return false;
    const float f = 1.0f / a;
    const Vec3 s = origin - v0;
    const float u = f * s.dot(h);
    if (u < 0.0f || u > 1.0f)
        return false;
    const Vec3 q = s.cross(e1);
    const float v = f * dir.dot(q);
    if (v < 0.0f || u + v > 1.0f)
        return false;
    const float t = f * e2.dot(q);
    if (t < 0.0f || t > max_t)
        return false;
    Vec3 n = e1.cross(e2);
    const float len = n.length();
    if (len <= 1.0e-12f)
        return false;
    n /= len;
    if (n.dot(dir) > 0.0f)
        n = -n;
    out_t = t;
    out_n = n;
    return true;
}

inline bool ray_sphere_local(const Vec3 &origin, const Vec3 &dir, float radius,
                             float max_t, float &out_t, Vec3 &out_n) {
    const float b = origin.dot(dir);
    const float c = origin.dot(origin) - radius * radius;
    if (c <= 0.0f)
        return false; // Rays starting inside are ignored (matches physics2d).
    const float disc = b * b - c;
    if (disc < 0.0f)
        return false;
    const float t = -b - std::sqrt(disc);
    if (t < 0.0f || t > max_t)
        return false;
    out_t = t;
    out_n = (origin + dir * t).normalized();
    return true;
}

} // namespace query_detail

// Exact 3D shape raycast for an already-normalized unit direction.
// Rays starting inside a solid shape are ignored (matches physics2d semantics).
inline std::optional<RaycastHit> ray_shape_unit(Vec3 origin, Vec3 direction, float max_distance,
                                                const Shape &shape, const Transform &transform,
                                                std::size_t index = 0) {
    if (const auto *s = std::get_if<Sphere>(&shape)) {
        float t = 0.0f;
        Vec3 ln{};
        if (!query_detail::ray_sphere_local(origin - transform.position, direction, s->radius, max_distance, t, ln))
            return std::nullopt;
        return RaycastHit{index, origin + direction * t, ln, t};
    }
    const bool aligned = transform.rotation.x == 0 && transform.rotation.y == 0 && transform.rotation.z == 0;
    if (aligned) {
        if (const auto *b = std::get_if<Box>(&shape)) {
            const Vec3 offset = origin - transform.position;
            const Vec3 &h = b->half_extents;
            if (std::abs(offset.x) < h.x && std::abs(offset.y) < h.y && std::abs(offset.z) < h.z)
                return std::nullopt;
            auto hit = ray_aabb(offset, direction, max_distance, {-h, h}, index);
            if (hit) hit->point = origin + direction * hit->distance;
            return hit;
        }
    }
    const Vec3 lo_o = inv_transform_point(transform, origin);
    const Vec3 lo_d = quat_inv_rotate(transform.rotation, direction);
    if (const auto *b = std::get_if<Box>(&shape)) {
        const Vec3 &h = b->half_extents;
        if (std::abs(lo_o.x) < h.x && std::abs(lo_o.y) < h.y && std::abs(lo_o.z) < h.z)
            return std::nullopt;
        const auto hit = ray_aabb(lo_o, lo_d, max_distance, AABB{-h, h}, index);
        if (!hit)
            return std::nullopt;
        return RaycastHit{index, origin + direction * hit->distance,
                          quat_rotate(transform.rotation, hit->normal).normalized(), hit->distance};
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        // Test cylinder side + top/bottom hemisphere caps.
        const float r = c->radius;
        const float hl = c->half_length;
        // Reject if starting inside.
        const float cy_clamped = std::clamp(lo_o.y, -hl, hl);
        const Vec3 inside_d{lo_o.x, lo_o.y - cy_clamped, lo_o.z};
        if (inside_d.length_squared() < r * r)
            return std::nullopt;

        bool hit = false;
        float best_t = max_distance;
        Vec3 best_n{};

        // Infinite cylinder in X-Z.
        const float a = lo_d.x * lo_d.x + lo_d.z * lo_d.z;
        if (a > 1.0e-12f) {
            const float bb = lo_o.x * lo_d.x + lo_o.z * lo_d.z;
            const float cc = lo_o.x * lo_o.x + lo_o.z * lo_o.z - r * r;
            const float disc = bb * bb - a * cc;
            if (disc >= 0.0f) {
                const float t = (-bb - std::sqrt(disc)) / a;
                if (t >= 0.0f && t < best_t) {
                    const float y = lo_o.y + lo_d.y * t;
                    if (y >= -hl && y <= hl) {
                        hit = true;
                        best_t = t;
                        best_n = Vec3{lo_o.x + lo_d.x * t, 0.0f, lo_o.z + lo_d.z * t}.normalized();
                    }
                }
            }
        }
        // End caps.
        const float caps[2] = {-hl, hl};
        for (float cy : caps) {
            float t = 0.0f;
            Vec3 ln{};
            if (query_detail::ray_sphere_local(lo_o - Vec3{0.0f, cy, 0.0f}, lo_d, r, best_t, t, ln)) {
                hit = true;
                best_t = t;
                best_n = ln;
            }
        }
        if (!hit)
            return std::nullopt;
        return RaycastHit{index, origin + direction * best_t,
                          quat_rotate(transform.rotation, best_n).normalized(), best_t};
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        if (cv->vertices.empty())
            return std::nullopt;
        // Exact GJK-Cast raycast: advance a zero-radius sphere along the ray via conservative advancement.
        const Shape point_shape{Sphere{0.0f}};
        Transform pt_t{origin, Quat::identity()};
        const DistanceResult start_d = gjk_distance(point_shape, pt_t, shape, transform);
        if (start_d.overlapping)
            return std::nullopt;
        float t = 0.0f;
        for (int iter = 0; iter < 32; ++iter) {
            pt_t.position = origin + direction * t;
            const DistanceResult d = gjk_distance(point_shape, pt_t, shape, transform);
            if (d.distance <= 1.0e-4f) {
                const Vec3 n = (-d.normal).normalized();
                return RaycastHit{index, pt_t.position, n, t};
            }
            const float closing = direction.dot(d.normal);
            if (closing <= 1.0e-6f)
                return std::nullopt;
            const float step = d.distance / closing;
            t += step;
            if (t > max_distance)
                return std::nullopt;
        }
        return std::nullopt;
    }
    if (const auto *tri = std::get_if<Triangle>(&shape)) {
        float distance{};
        Vec3 normal{};
        const auto &v = tri->vertices;
        if (query_detail::ray_triangle(lo_o, lo_d, v[0], v[1], v[2], max_distance, distance, normal))
            return RaycastHit{index, origin + direction * distance,
                              quat_rotate(transform.rotation, normal), distance};
        return std::nullopt;
    }
    if (const auto *m = triangle_surface(shape)) {
        if (m->triangles.empty())
            return std::nullopt;
        bool hit = false;
        float best_t = max_distance;
        Vec3 best_n{};
        const AABB ray_box = AABB{lo_o.component_min(lo_o + lo_d * max_distance),
                                  lo_o.component_max(lo_o + lo_d * max_distance)};
        m->query_local_aabb(ray_box, [&](int ti) {
            const auto &tri = m->triangles[static_cast<std::size_t>(ti)];
            if (tri.i0 >= m->vertices.size() || tri.i1 >= m->vertices.size() || tri.i2 >= m->vertices.size())
                return;
            float t = 0.0f;
            Vec3 n{};
            if (query_detail::ray_triangle(lo_o, lo_d, m->vertices[tri.i0], m->vertices[tri.i1],
                                           m->vertices[tri.i2], best_t, t, n)) {
                hit = true;
                best_t = t;
                best_n = n;
            }
        });
        if (!hit)
            return std::nullopt;
        return RaycastHit{index, origin + direction * best_t,
                          quat_rotate(transform.rotation, best_n).normalized(), best_t};
    }
    return std::nullopt;
}

inline ClosestPointHit closest_point_on_shape(Vec3 query, const Shape &shape,
                                              const Transform &transform,
                                              std::size_t index = 0) {
    const Vec3 local_q = inv_transform_point(transform, query);

    if (const auto *s = std::get_if<Sphere>(&shape)) {
        const float dist = local_q.length();
        if (dist <= s->radius) {
            const Vec3 n = dist > 1.0e-6f ? quat_rotate(transform.rotation, local_q / dist) : Vec3::up();
            return {index, query, n, 0.0f, true};
        }
        const Vec3 wn = quat_rotate(transform.rotation, local_q / dist).normalized();
        return {index, transform.position + wn * s->radius, wn, dist - s->radius, false};
    }
    if (const auto *b = std::get_if<Box>(&shape)) {
        const Vec3 &h = b->half_extents;
        const Vec3 clamped{std::clamp(local_q.x, -h.x, h.x),
                           std::clamp(local_q.y, -h.y, h.y),
                           std::clamp(local_q.z, -h.z, h.z)};
        const Vec3 diff = local_q - clamped;
        const float d = diff.length();
        if (d > 1.0e-7f) {
            return {index, transform_point(transform, clamped),
                    quat_rotate(transform.rotation, diff / d).normalized(), d, false};
        }
        const float dx = h.x - std::abs(local_q.x);
        const float dy = h.y - std::abs(local_q.y);
        const float dz = h.z - std::abs(local_q.z);
        Vec3 ln{};
        if (dx <= dy && dx <= dz) ln = {local_q.x >= 0.0f ? 1.0f : -1.0f, 0.0f, 0.0f};
        else if (dy <= dz) ln = {0.0f, local_q.y >= 0.0f ? 1.0f : -1.0f, 0.0f};
        else ln = {0.0f, 0.0f, local_q.z >= 0.0f ? 1.0f : -1.0f};
        return {index, query, quat_rotate(transform.rotation, ln).normalized(), 0.0f, true};
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        const Vec3 seg{0.0f, std::clamp(local_q.y, -c->half_length, c->half_length), 0.0f};
        const Vec3 diff = local_q - seg;
        const float d = diff.length();
        if (d <= c->radius) {
            const Vec3 n = d > 1.0e-6f ? quat_rotate(transform.rotation, diff / d) : Vec3::right();
            return {index, query, n, 0.0f, true};
        }
        const Vec3 ln = diff / d;
        return {index, transform_point(transform, seg + ln * c->radius),
                quat_rotate(transform.rotation, ln).normalized(), d - c->radius, false};
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        if (cv->vertices.empty())
            return {index, transform.position, Vec3::up(), (query - transform.position).length(), false};
        const DistanceResult dr = gjk_distance(Shape{Sphere{0.0f}}, Transform{query, Quat::identity()},
                                               shape, transform);
        if (dr.overlapping)
            return {index, query, Vec3::up(), 0.0f, true};
        return {index, dr.point_b, (-dr.normal).normalized(), dr.distance, false};
    }
    if (const auto *tri = std::get_if<Triangle>(&shape)) {
        float u{}, v{}, w{};
        const auto &p = tri->vertices;
        const Vec3 cp = detail::closest_point_on_triangle(local_q, p[0], p[1], p[2], u, v, w);
        const Vec3 delta = local_q - cp;
        const float d = delta.length();
        const Vec3 normal = d > 1.0e-6f ? delta / d : (p[1] - p[0]).cross(p[2] - p[0]).normalized();
        return {index, transform_point(transform, cp), quat_rotate(transform.rotation, normal), d, d <= 1.0e-6f};
    }
    if (const auto *m = triangle_surface(shape)) {
        ClosestPointHit best{index, transform.position, Vec3::up(),
                             std::numeric_limits<float>::max(), false};
        m->query_local_aabb(m->closest_search_bounds(local_q), [&](int ti) {
            const auto &tri = m->triangles[ti];
            if (tri.i0 >= m->vertices.size() || tri.i1 >= m->vertices.size() || tri.i2 >= m->vertices.size())
                return;
            float u = 0, v = 0, w = 0;
            const Vec3 cp = detail::closest_point_on_triangle(
                local_q, m->vertices[tri.i0], m->vertices[tri.i1], m->vertices[tri.i2], u, v, w);
            const Vec3 diff = local_q - cp;
            const float d = diff.length();
            if (d < best.distance) {
                const Vec3 ln = d > 1.0e-6f ? (diff / d) : m->tri_normals[ti];
                best = {index, transform_point(transform, cp),
                        quat_rotate(transform.rotation, ln).normalized(), d, d <= 1.0e-6f};
            }
        });
        return best;
    }
    return {index, transform.position, Vec3::up(), (query - transform.position).length(), false};
}

// 3D linear shape cast via Conservative Advancement (GJK-Cast).
inline std::optional<ShapeCastHit> shape_cast_pair(const Shape &moving, const Transform &start,
                                                   Vec3 translation, float max_fraction,
                                                   const Shape &target, const Transform &target_t,
                                                   std::size_t index = 0) {
    if (max_fraction <= 0.0f)
        return std::nullopt;
    if (const auto *mesh = triangle_surface(target)) {
        // Test moving shape sweep against each overlapping triangle in mesh BVH.
        const AABB a0 = compute_aabb(moving, start);
        const AABB a1 = compute_aabb(moving, {start.position + translation * max_fraction, start.rotation});
        const AABB swept_world{a0.min.component_min(a1.min), a0.max.component_max(a1.max)};
        const Vec3 wc = swept_world.center();
        const Vec3 wh = swept_world.half_extents();
        const Mat3 R_inv = target_t.rotation.normalized().conjugate().to_mat3();
        const Vec3 lc = R_inv * (wc - target_t.position);
        const Vec3 lext{
            std::abs(R_inv.m[0][0]) * wh.x + std::abs(R_inv.m[0][1]) * wh.y + std::abs(R_inv.m[0][2]) * wh.z,
            std::abs(R_inv.m[1][0]) * wh.x + std::abs(R_inv.m[1][1]) * wh.y + std::abs(R_inv.m[1][2]) * wh.z,
            std::abs(R_inv.m[2][0]) * wh.x + std::abs(R_inv.m[2][1]) * wh.y + std::abs(R_inv.m[2][2]) * wh.z,
        };
        std::optional<ShapeCastHit> best;
        float limit = max_fraction;
        mesh->query_local_aabb({lc - lext, lc + lext}, [&](int ti) {
            const auto &tri = mesh->triangles[static_cast<std::size_t>(ti)];
            if (tri.i0 >= mesh->vertices.size() || tri.i1 >= mesh->vertices.size() || tri.i2 >= mesh->vertices.size())
                return;
            const Shape tri_shape{Triangle{{mesh->vertices[tri.i0], mesh->vertices[tri.i1], mesh->vertices[tri.i2]}}};
            if (auto h = shape_cast_pair(moving, start, translation, limit, tri_shape, target_t, index)) {
                if (!best || h->fraction < best->fraction) {
                    best = h;
                    limit = h->fraction;
                }
            }
        });
        return best;
    }

    float t = 0.0f;
    Transform cur = start;
    DistanceResult d = gjk_distance(moving, cur, target, target_t);
    if (d.overlapping) {
        Vec3 n = -d.normal;
        Vec3 hit_pt = d.point_b;
        if (n.length_squared() < 1.0e-8f) {
            const Manifold m = collide(moving, cur, target, target_t);
            if (m.count > 0 && m.normal.length_squared() > 1.0e-8f) {
                n = -m.normal;
                hit_pt = m.points[0].position;
            } else {
                n = translation.length_squared() > 1.0e-12f ? -translation.normalized() : Vec3{0.0f, 1.0f, 0.0f};
            }
        }
        return ShapeCastHit{index, hit_pt, n.normalized(), 0.0f};
    }

    constexpr float kTol = 1.0e-4f;
    Vec3 separating_normal = -d.normal;
    Vec3 witness = d.point_b;
    for (int iter = 0; iter < 32; ++iter) {
        // At overlap GJK no longer has a separating axis. Keep the last
        // reliable one, especially for glancing sweeps along a floor or wall.
        if (d.overlapping || d.distance <= kTol)
            return ShapeCastHit{index, d.overlapping ? witness : d.point_b, separating_normal.normalized(), t};
        separating_normal = -d.normal;
        witness = d.point_b;
        const float closing = translation.dot(d.normal);
        if (closing <= 1.0e-6f)
            return std::nullopt;
        const float dt = d.distance / closing;
        t += dt;
        if (t > max_fraction)
            return std::nullopt;
        cur.position = start.position + translation * t;
        d = gjk_distance(moving, cur, target, target_t);
    }
    return std::nullopt;
}

} // namespace butter::physics3d
