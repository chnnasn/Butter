#pragma once

#include "butter/math/aabb.h"
#include "butter/math/mat3.h"
#include "butter/math/quat.h"
#include "butter/math/transform.h"
#include "butter/math/vec3.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <utility>
#include <variant>
#include <vector>

namespace butter::physics3d {

using math::AABB;
using math::Mat3;
using math::Quat;
using math::Transform;
using math::Vec3;

inline constexpr float kPi = 3.14159265358979323846f;
inline constexpr float kTwoPi = 2.0f * kPi;

// Fast quaternion vector rotation without building a 3x3 matrix.
inline Vec3 quat_rotate(const Quat &q, const Vec3 &v) {
    const Vec3 u{q.x, q.y, q.z};
    const Vec3 t = u.cross(v) * 2.0f;
    return v + t * q.w + u.cross(t);
}

inline Vec3 quat_inv_rotate(const Quat &q, const Vec3 &v) {
    const Vec3 u{-q.x, -q.y, -q.z};
    const Vec3 t = u.cross(v) * 2.0f;
    return v + t * q.w + u.cross(t);
}

inline bool same_quat(const Quat &a, const Quat &b) {
    return a.w == b.w && a.x == b.x && a.y == b.y && a.z == b.z;
}

inline bool same_transform(const Transform &a, const Transform &b) {
    return a.position == b.position && same_quat(a.rotation, b.rotation);
}

inline Vec3 transform_point(const Transform &t, const Vec3 &p) {
    return t.position + quat_rotate(t.rotation, p);
}

inline Vec3 inv_transform_point(const Transform &t, const Vec3 &p) {
    return quat_inv_rotate(t.rotation, p - t.position);
}

inline Transform compose_transform(const Transform &parent, const Transform &local) {
    return {parent.position + quat_rotate(parent.rotation, local.position),
            (parent.rotation * local.rotation).normalized()};
}

inline Mat3 mat3_add(const Mat3 &a, const Mat3 &b) {
    Mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r.m[i][j] = a.m[i][j] + b.m[i][j];
    return r;
}

inline Mat3 mat3_scale(const Mat3 &a, float s) {
    Mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r.m[i][j] = a.m[i][j] * s;
    return r;
}

inline Mat3 mat3_inverse(const Mat3 &m) {
    const float c00 = m.m[1][1] * m.m[2][2] - m.m[1][2] * m.m[2][1];
    const float c01 = m.m[1][2] * m.m[2][0] - m.m[1][0] * m.m[2][2];
    const float c02 = m.m[1][0] * m.m[2][1] - m.m[1][1] * m.m[2][0];
    const float det = m.m[0][0] * c00 + m.m[0][1] * c01 + m.m[0][2] * c02;
    if (!std::isfinite(det) || std::abs(det) <= 1.0e-12f)
        return Mat3::zero();
    const float inv_det = 1.0f / det;
    return Mat3{
        c00 * inv_det,
        (m.m[0][2] * m.m[2][1] - m.m[0][1] * m.m[2][2]) * inv_det,
        (m.m[0][1] * m.m[1][2] - m.m[0][2] * m.m[1][1]) * inv_det,
        c01 * inv_det,
        (m.m[0][0] * m.m[2][2] - m.m[0][2] * m.m[2][0]) * inv_det,
        (m.m[0][2] * m.m[1][0] - m.m[0][0] * m.m[1][2]) * inv_det,
        c02 * inv_det,
        (m.m[0][1] * m.m[2][0] - m.m[0][0] * m.m[2][1]) * inv_det,
        (m.m[0][0] * m.m[1][1] - m.m[0][1] * m.m[1][0]) * inv_det,
    };
}

inline void build_tangent_basis(const Vec3 &n, Vec3 &t1, Vec3 &t2) {
    if (std::abs(n.x) >= 0.57735f)
        t1 = Vec3{n.y, -n.x, 0.0f}.normalized();
    else
        t1 = Vec3{0.0f, n.z, -n.y}.normalized();
    t2 = n.cross(t1).normalized();
}

// ---------------------------------------------------------------------------
// 3D Shapes (value semantics, matching physics2d::Shape std::variant design)
// ---------------------------------------------------------------------------

struct Sphere {
    float radius{0.5f};
};

struct Box {
    Vec3 half_extents{0.5f, 0.5f, 0.5f};
};

// Y-aligned capsule: segment from (0, -half_length, 0) to (0, +half_length, 0) + radius.
struct Capsule {
    float radius{0.5f};
    float half_length{0.5f};
};

struct Convex {
    std::vector<Vec3> vertices;
    Vec3 centroid{};
    float bounding_radius{0.0f};

    Convex() = default;
    explicit Convex(std::vector<Vec3> pts) : vertices(std::move(pts)) { finalize(); }

    void finalize() {
        centroid = {};
        bounding_radius = 0.0f;
        if (vertices.empty())
            return;
        for (const auto &v : vertices)
            centroid += v;
        centroid /= static_cast<float>(vertices.size());
        float max_r2 = 0.0f;
        for (const auto &v : vertices)
            max_r2 = std::max(max_r2, (v - centroid).length_squared());
        bounding_radius = std::sqrt(max_r2);
    }
};

struct Mesh {
    struct Triangle {
        std::uint32_t i0{0}, i1{0}, i2{0};
    };
    struct BvhNode {
        AABB bounds{};
        int left{-1};
        int right{-1};
        int tri_start{0};
        int tri_count{0};
    };

    std::vector<Vec3> vertices;
    std::vector<Triangle> triangles;
    // Per-triangle outward unit normal and 3 neighbor normals for internal-edge clamping.
    std::vector<Vec3> tri_normals;
    std::vector<std::array<int, 3>> edge_neighbors;
    std::vector<BvhNode> bvh;
    std::vector<int> tri_order;
    AABB local_bounds{};
    std::uint64_t geometry_version{0};

    Mesh() = default;
    Mesh(std::vector<Vec3> verts, std::vector<Triangle> tris)
        : vertices(std::move(verts)), triangles(std::move(tris)) {
        build_acceleration();
    }

    void build_acceleration() {
        ++geometry_version;
        tri_normals.assign(triangles.size(), Vec3::up());
        edge_neighbors.assign(triangles.size(), {-1, -1, -1});
        bvh.clear();
        tri_order.clear();
        local_bounds = AABB::empty();
        if (vertices.empty() || triangles.empty())
            return;

        for (const auto &v : vertices)
            local_bounds.encapsulate(v);

        // Compute triangle normals and build undirected edge adjacency for internal-edge correction.
        struct EdgeRef {
            std::uint64_t key;
            int tri;
            int edge;
        };
        std::vector<EdgeRef> edges;
        edges.reserve(triangles.size() * 3);

        for (std::size_t ti = 0; ti < triangles.size(); ++ti) {
            const auto &t = triangles[ti];
            if (t.i0 >= vertices.size() || t.i1 >= vertices.size() || t.i2 >= vertices.size())
                continue;
            const Vec3 &a = vertices[t.i0];
            const Vec3 &b = vertices[t.i1];
            const Vec3 &c = vertices[t.i2];
            const Vec3 n = (b - a).cross(c - a);
            const float len = n.length();
            tri_normals[ti] = len > 1.0e-12f ? (n / len) : Vec3::up();
            const std::uint32_t idx[3] = {t.i0, t.i1, t.i2};
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t u = idx[e];
                const std::uint32_t v = idx[(e + 1) % 3];
                const std::uint64_t lo = std::min(u, v);
                const std::uint64_t hi = std::max(u, v);
                edges.push_back({(lo << 32) | hi, static_cast<int>(ti), e});
            }
        }
        std::sort(edges.begin(), edges.end(),
                  [](const EdgeRef &x, const EdgeRef &y) { return x.key < y.key; });
        for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
            if (edges[i].key == edges[i + 1].key && edges[i].tri != edges[i + 1].tri) {
                edge_neighbors[edges[i].tri][edges[i].edge] = edges[i + 1].tri;
                edge_neighbors[edges[i + 1].tri][edges[i + 1].edge] = edges[i].tri;
            }
        }

        // Build top-down midpoint BVH.
        tri_order.resize(triangles.size());
        for (std::size_t i = 0; i < triangles.size(); ++i)
            tri_order[i] = static_cast<int>(i);
        bvh.reserve(triangles.size() * 2);
        build_bvh_node(0, static_cast<int>(triangles.size()));
    }

    template <class Visitor>
    void query_local_aabb(const AABB &area, Visitor &&visitor) const {
        if (bvh.empty())
            return;
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0) {
            const BvhNode &node = bvh[static_cast<std::size_t>(stack[--top])];
            if (!node.bounds.overlaps(area))
                continue;
            if (node.tri_count > 0) {
                for (int k = 0; k < node.tri_count; ++k)
                    visitor(tri_order[static_cast<std::size_t>(node.tri_start + k)]);
            } else {
                if (node.left >= 0 && top < 128) stack[top++] = node.left;
                if (node.right >= 0 && top < 128) stack[top++] = node.right;
            }
        }
    }

  private:
    AABB tri_bounds(int ti) const {
        const auto &t = triangles[static_cast<std::size_t>(ti)];
        AABB b = AABB::empty();
        if (t.i0 < vertices.size()) b.encapsulate(vertices[t.i0]);
        if (t.i1 < vertices.size()) b.encapsulate(vertices[t.i1]);
        if (t.i2 < vertices.size()) b.encapsulate(vertices[t.i2]);
        return b;
    }

    Vec3 tri_centroid(int ti) const {
        const auto &t = triangles[static_cast<std::size_t>(ti)];
        if (t.i0 >= vertices.size() || t.i1 >= vertices.size() || t.i2 >= vertices.size())
            return {};
        return (vertices[t.i0] + vertices[t.i1] + vertices[t.i2]) * (1.0f / 3.0f);
    }

    int build_bvh_node(int start, int count) {
        const int node_idx = static_cast<int>(bvh.size());
        bvh.push_back(BvhNode{});
        AABB bounds = AABB::empty();
        AABB cent_bounds = AABB::empty();
        for (int i = 0; i < count; ++i) {
            const int ti = tri_order[static_cast<std::size_t>(start + i)];
            bounds.encapsulate(tri_bounds(ti));
            cent_bounds.encapsulate(tri_centroid(ti));
        }
        bvh[static_cast<std::size_t>(node_idx)].bounds = bounds;
        if (count <= 4) {
            bvh[static_cast<std::size_t>(node_idx)].tri_start = start;
            bvh[static_cast<std::size_t>(node_idx)].tri_count = count;
            return node_idx;
        }
        const Vec3 ext = cent_bounds.extents();
        int axis = 0;
        if (ext.y > ext.x && ext.y >= ext.z) axis = 1;
        else if (ext.z > ext.x && ext.z > ext.y) axis = 2;
        const float mid = cent_bounds.center()[axis];
        auto begin_it = tri_order.begin() + start;
        auto end_it = begin_it + count;
        auto split_it = std::partition(begin_it, end_it, [&](int ti) {
            return tri_centroid(ti)[axis] < mid;
        });
        int left_count = static_cast<int>(split_it - begin_it);
        if (left_count <= 0 || left_count >= count)
            left_count = count / 2;
        const int left = build_bvh_node(start, left_count);
        const int right = build_bvh_node(start + left_count, count - left_count);
        bvh[static_cast<std::size_t>(node_idx)].left = left;
        bvh[static_cast<std::size_t>(node_idx)].right = right;
        return node_idx;
    }
};

using Shape = std::variant<Sphere, Box, Capsule, Convex, Mesh>;

// ---------------------------------------------------------------------------
// Mass & full 3x3 Inertia Tensor (with Parallel-Axis Theorem)
// ---------------------------------------------------------------------------

struct MassData {
    float mass{0.0f};
    Vec3 center{};
    Mat3 inertia{Mat3::zero()};
};

inline MassData mass_data(const Shape &shape, float density) {
    if (density <= 0.0f)
        return {};
    if (const auto *s = std::get_if<Sphere>(&shape)) {
        const float r = std::max(s->radius, 0.0f);
        const float m = (4.0f / 3.0f) * kPi * r * r * r * density;
        const float i = 0.4f * m * r * r;
        return {m, {}, Mat3::diagonal(i, i, i)};
    }
    if (const auto *b = std::get_if<Box>(&shape)) {
        const float sx = std::max(b->half_extents.x * 2.0f, 0.0f);
        const float sy = std::max(b->half_extents.y * 2.0f, 0.0f);
        const float sz = std::max(b->half_extents.z * 2.0f, 0.0f);
        const float m = sx * sy * sz * density;
        const float ix = (m / 12.0f) * (sy * sy + sz * sz);
        const float iy = (m / 12.0f) * (sx * sx + sz * sz);
        const float iz = (m / 12.0f) * (sx * sx + sy * sy);
        return {m, {}, Mat3::diagonal(ix, iy, iz)};
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        const float r = std::max(c->radius, 0.0f);
        const float h = std::max(c->half_length * 2.0f, 0.0f);
        const float m_cyl = kPi * r * r * h * density;
        const float m_sph = (4.0f / 3.0f) * kPi * r * r * r * density;
        const float m = m_cyl + m_sph;
        const float iy = 0.5f * m_cyl * r * r + 0.4f * m_sph * r * r;
        const float ixz = m_cyl * (0.25f * r * r + (h * h) / 12.0f) +
                          m_sph * (0.4f * r * r + 0.25f * h * h + 0.375f * h * r);
        return {m, {}, Mat3::diagonal(ixz, iy, ixz)};
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        if (cv->vertices.empty())
            return {};
        AABB box = AABB::empty();
        Vec3 c{};
        for (const auto &v : cv->vertices) {
            box.encapsulate(v);
            c += v;
        }
        c /= static_cast<float>(cv->vertices.size());
        const Vec3 ext = box.extents();
        const float m = std::max(ext.x * ext.y * ext.z * density * 0.5f, 1.0e-4f);
        const float ix = (m / 12.0f) * (ext.y * ext.y + ext.z * ext.z);
        const float iy = (m / 12.0f) * (ext.x * ext.x + ext.z * ext.z);
        const float iz = (m / 12.0f) * (ext.x * ext.x + ext.y * ext.y);
        return {m, c, Mat3::diagonal(ix, iy, iz)};
    }
    // Triangle meshes are static/kinematic by default; return zero mass.
    return {};
}

// Transform local mass data into parent frame using rotation + parallel-axis theorem.
inline MassData transformed(const MassData &data, const Transform &local) {
    if (data.mass <= 0.0f)
        return {};
    const Mat3 R = local.rotation.normalized().to_mat3();
    const Mat3 I_rot = R * data.inertia * R.transposed();
    const Vec3 center = local.position + quat_rotate(local.rotation, data.center);
    return {data.mass, center, I_rot};
}

// Combine two MassData values (both expressed in the same parent frame) via parallel-axis theorem.
inline MassData combine(const MassData &a, const MassData &b) {
    if (a.mass <= 0.0f) return b;
    if (b.mass <= 0.0f) return a;
    const float m = a.mass + b.mass;
    const Vec3 c = (a.center * a.mass + b.center * b.mass) / m;
    auto shift = [](const Mat3 &I, float mass, const Vec3 &d) -> Mat3 {
        const float d2 = d.length_squared();
        Mat3 out = I;
        out.m[0][0] += mass * (d2 - d.x * d.x);
        out.m[0][1] -= mass * (d.x * d.y);
        out.m[0][2] -= mass * (d.x * d.z);
        out.m[1][0] -= mass * (d.y * d.x);
        out.m[1][1] += mass * (d2 - d.y * d.y);
        out.m[1][2] -= mass * (d.y * d.z);
        out.m[2][0] -= mass * (d.z * d.x);
        out.m[2][1] -= mass * (d.z * d.y);
        out.m[2][2] += mass * (d2 - d.z * d.z);
        return out;
    };
    const Mat3 Ia = shift(a.inertia, a.mass, a.center - c);
    const Mat3 Ib = shift(b.inertia, b.mass, b.center - c);
    return {m, c, mat3_add(Ia, Ib)};
}

// ---------------------------------------------------------------------------
// Shape Hashing, Bounding Radius & AABB
// ---------------------------------------------------------------------------

inline std::uint64_t hash_combine_u64(std::uint64_t h, std::uint64_t v) {
    h ^= v + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    return h;
}

inline std::uint64_t hash_float(std::uint64_t h, float f) {
    const float norm = (f == 0.0f) ? 0.0f : f;
    return hash_combine_u64(h, static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(norm)));
}

inline std::uint64_t shape_hash(const Shape &shape) {
    std::uint64_t h = static_cast<std::uint64_t>(shape.index()) + 1u;
    if (const auto *s = std::get_if<Sphere>(&shape)) {
        return hash_float(h, s->radius);
    }
    if (const auto *b = std::get_if<Box>(&shape)) {
        h = hash_float(h, b->half_extents.x);
        h = hash_float(h, b->half_extents.y);
        return hash_float(h, b->half_extents.z);
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        h = hash_float(h, c->radius);
        return hash_float(h, c->half_length);
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        h = hash_combine_u64(h, cv->vertices.size());
        for (const auto &v : cv->vertices) {
            h = hash_float(h, v.x);
            h = hash_float(h, v.y);
            h = hash_float(h, v.z);
        }
        return h;
    }
    if (const auto *m = std::get_if<Mesh>(&shape)) {
        h = hash_combine_u64(h, m->geometry_version);
        h = hash_combine_u64(h, m->vertices.size());
        h = hash_combine_u64(h, m->triangles.size());
        if (!m->local_bounds.is_empty()) {
            h = hash_float(h, m->local_bounds.min.x);
            h = hash_float(h, m->local_bounds.min.y);
            h = hash_float(h, m->local_bounds.min.z);
            h = hash_float(h, m->local_bounds.max.x);
            h = hash_float(h, m->local_bounds.max.y);
            h = hash_float(h, m->local_bounds.max.z);
        }
        return h;
    }
    return h;
}

inline float bounding_radius(const Shape &shape) {
    if (const auto *s = std::get_if<Sphere>(&shape))
        return std::max(s->radius, 0.0f);
    if (const auto *b = std::get_if<Box>(&shape))
        return b->half_extents.length();
    if (const auto *c = std::get_if<Capsule>(&shape))
        return c->half_length + c->radius;
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        float r2 = 0.0f;
        for (const auto &v : cv->vertices)
            r2 = std::max(r2, v.length_squared());
        return std::sqrt(r2);
    }
    if (const auto *m = std::get_if<Mesh>(&shape)) {
        if (m->local_bounds.is_empty())
            return 0.0f;
        return std::max(m->local_bounds.min.length(), m->local_bounds.max.length());
    }
    return 0.0f;
}

inline AABB compute_aabb(const Shape &shape, const Transform &t) {
    if (const auto *s = std::get_if<Sphere>(&shape)) {
        const Vec3 r{s->radius, s->radius, s->radius};
        return {t.position - r, t.position + r};
    }
    if (const auto *b = std::get_if<Box>(&shape)) {
        const Mat3 R = t.rotation.normalized().to_mat3();
        const Vec3 &h = b->half_extents;
        const Vec3 ext{
            std::abs(R.m[0][0]) * h.x + std::abs(R.m[0][1]) * h.y + std::abs(R.m[0][2]) * h.z,
            std::abs(R.m[1][0]) * h.x + std::abs(R.m[1][1]) * h.y + std::abs(R.m[1][2]) * h.z,
            std::abs(R.m[2][0]) * h.x + std::abs(R.m[2][1]) * h.y + std::abs(R.m[2][2]) * h.z,
        };
        return {t.position - ext, t.position + ext};
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        const Vec3 axis = quat_rotate(t.rotation, Vec3{0.0f, c->half_length, 0.0f});
        const Vec3 p0 = t.position - axis;
        const Vec3 p1 = t.position + axis;
        const Vec3 r{c->radius, c->radius, c->radius};
        return {p0.component_min(p1) - r, p0.component_max(p1) + r};
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        AABB box = AABB::empty();
        for (const auto &v : cv->vertices)
            box.encapsulate(transform_point(t, v));
        return box;
    }
    if (const auto *m = std::get_if<Mesh>(&shape)) {
        if (m->local_bounds.is_empty())
            return AABB::empty();
        const Vec3 c = m->local_bounds.center();
        const Vec3 h = m->local_bounds.half_extents();
        const Mat3 R = t.rotation.normalized().to_mat3();
        const Vec3 wc = t.position + R * c;
        const Vec3 ext{
            std::abs(R.m[0][0]) * h.x + std::abs(R.m[0][1]) * h.y + std::abs(R.m[0][2]) * h.z,
            std::abs(R.m[1][0]) * h.x + std::abs(R.m[1][1]) * h.y + std::abs(R.m[1][2]) * h.z,
            std::abs(R.m[2][0]) * h.x + std::abs(R.m[2][1]) * h.y + std::abs(R.m[2][2]) * h.z,
        };
        return {wc - ext, wc + ext};
    }
    return AABB::empty();
}

// ---------------------------------------------------------------------------
// Support Functions & 3D GJK Distance (for Convex, ClosestPoint, ShapeCast, CCD)
// ---------------------------------------------------------------------------

inline Vec3 support_local(const Shape &shape, const Vec3 &dir) {
    if (const auto *s = std::get_if<Sphere>(&shape)) {
        const float l2 = dir.length_squared();
        return l2 > 1.0e-12f ? dir * (s->radius / std::sqrt(l2)) : Vec3{s->radius, 0.0f, 0.0f};
    }
    if (const auto *b = std::get_if<Box>(&shape)) {
        return {dir.x >= 0.0f ? b->half_extents.x : -b->half_extents.x,
                dir.y >= 0.0f ? b->half_extents.y : -b->half_extents.y,
                dir.z >= 0.0f ? b->half_extents.z : -b->half_extents.z};
    }
    if (const auto *c = std::get_if<Capsule>(&shape)) {
        const float l2 = dir.length_squared();
        const Vec3 cap = l2 > 1.0e-12f ? dir * (c->radius / std::sqrt(l2)) : Vec3{0.0f, c->radius, 0.0f};
        return cap + Vec3{0.0f, dir.y >= 0.0f ? c->half_length : -c->half_length, 0.0f};
    }
    if (const auto *cv = std::get_if<Convex>(&shape)) {
        if (cv->vertices.empty())
            return {};
        float best = -std::numeric_limits<float>::infinity();
        Vec3 best_v = cv->vertices[0];
        for (const auto &v : cv->vertices) {
            const float d = v.dot(dir);
            if (d > best) {
                best = d;
                best_v = v;
            }
        }
        return best_v;
    }
    return {};
}

inline Vec3 support_world(const Shape &shape, const Transform &t, const Vec3 &world_dir) {
    const Vec3 local_dir = quat_inv_rotate(t.rotation, world_dir);
    return t.position + quat_rotate(t.rotation, support_local(shape, local_dir));
}

struct DistanceResult {
    Vec3 point_a{};
    Vec3 point_b{};
    Vec3 normal{0.0f, 1.0f, 0.0f};
    float distance{0.0f};
    bool overlapping{false};
};

namespace detail {

struct GjkVertex {
    Vec3 p{};  // a - b
    Vec3 a{};
    Vec3 b{};
};

inline Vec3 closest_point_on_triangle(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &c,
                                      float &u, float &v, float &w) {
    const Vec3 ab = b - a;
    const Vec3 ac = c - a;
    const Vec3 ap = p - a;
    const float d1 = ab.dot(ap);
    const float d2 = ac.dot(ap);
    if (d1 <= 0.0f && d2 <= 0.0f) { u = 1.0f; v = 0.0f; w = 0.0f; return a; }

    const Vec3 bp = p - b;
    const float d3 = ab.dot(bp);
    const float d4 = ac.dot(bp);
    if (d3 >= 0.0f && d4 <= d3) { u = 0.0f; v = 1.0f; w = 0.0f; return b; }

    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        v = d1 / std::max(d1 - d3, 1.0e-12f);
        u = 1.0f - v; w = 0.0f;
        return a + ab * v;
    }

    const Vec3 cp = p - c;
    const float d5 = ab.dot(cp);
    const float d6 = ac.dot(cp);
    if (d6 >= 0.0f && d5 <= d6) { u = 0.0f; v = 0.0f; w = 1.0f; return c; }

    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        w = d2 / std::max(d2 - d6, 1.0e-12f);
        u = 1.0f - w; v = 0.0f;
        return a + ac * w;
    }

    const float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        const float t = (d4 - d3) / std::max((d4 - d3) + (d5 - d6), 1.0e-12f);
        u = 0.0f; v = 1.0f - t; w = t;
        return b + (c - b) * t;
    }

    const float denom = 1.0f / std::max(va + vb + vc, 1.0e-12f);
    v = vb * denom;
    w = vc * denom;
    u = 1.0f - v - w;
    return a + ab * v + ac * w;
}

inline Vec3 closest_point_on_segment(const Vec3 &p, const Vec3 &a, const Vec3 &b, float &t_out) {
    const Vec3 ab = b - a;
    const float l2 = ab.length_squared();
    if (l2 <= 1.0e-12f) {
        t_out = 0.0f;
        return a;
    }
    t_out = std::clamp((p - a).dot(ab) / l2, 0.0f, 1.0f);
    return a + ab * t_out;
}

inline void closest_points_segments(const Vec3 &p1, const Vec3 &q1,
                                    const Vec3 &p2, const Vec3 &q2,
                                    float &s, float &t, Vec3 &c1, Vec3 &c2) {
    const Vec3 d1 = q1 - p1;
    const Vec3 d2 = q2 - p2;
    const Vec3 r = p1 - p2;
    const float a = d1.dot(d1);
    const float e = d2.dot(d2);
    const float f = d2.dot(r);
    constexpr float eps = 1.0e-12f;
    if (a <= eps && e <= eps) {
        s = t = 0.0f;
        c1 = p1; c2 = p2;
        return;
    }
    if (a <= eps) {
        s = 0.0f;
        t = std::clamp(f / e, 0.0f, 1.0f);
    } else {
        const float c = d1.dot(r);
        if (e <= eps) {
            t = 0.0f;
            s = std::clamp(-c / a, 0.0f, 1.0f);
        } else {
            const float b = d1.dot(d2);
            const float denom = a * e - b * b;
            s = (denom != 0.0f) ? std::clamp((b * f - c * e) / denom, 0.0f, 1.0f) : 0.0f;
            t = (b * s + f) / e;
            if (t < 0.0f) {
                t = 0.0f;
                s = std::clamp(-c / a, 0.0f, 1.0f);
            } else if (t > 1.0f) {
                t = 1.0f;
                s = std::clamp((b - c) / a, 0.0f, 1.0f);
            }
        }
    }
    c1 = p1 + d1 * s;
    c2 = p2 + d2 * t;
}

inline bool point_in_tetrahedron(const Vec3 &a, const Vec3 &b, const Vec3 &c, const Vec3 &d) {
    auto same_side = [](const Vec3 &v1, const Vec3 &v2, const Vec3 &v3, const Vec3 &v4) {
        const Vec3 n = (v2 - v1).cross(v3 - v1);
        const float d4 = n.dot(v4 - v1);
        const float d0 = n.dot(-v1);
        return (d4 >= 0.0f && d0 >= 0.0f) || (d4 <= 0.0f && d0 <= 0.0f);
    };
    return same_side(a, b, c, d) && same_side(b, c, d, a) &&
           same_side(c, d, a, b) && same_side(d, a, b, c);
}

} // namespace detail

// 3D GJK separation distance between two convex shapes.
inline DistanceResult gjk_distance(const Shape &shape_a, const Transform &ta,
                                   const Shape &shape_b, const Transform &tb) {
    DistanceResult out{};
    detail::GjkVertex simplex[4];
    int count = 0;

    Vec3 dir = ta.position - tb.position;
    if (dir.length_squared() < 1.0e-12f)
        dir = Vec3{1.0f, 0.0f, 0.0f};

    auto make_support = [&](const Vec3 &d) -> detail::GjkVertex {
        const Vec3 sa = support_world(shape_a, ta, d);
        const Vec3 sb = support_world(shape_b, tb, -d);
        return {sa - sb, sa, sb};
    };

    simplex[count++] = make_support(dir);
    dir = -simplex[0].p;

    for (int iter = 0; iter < 32; ++iter) {
        const float dir_len2 = dir.length_squared();
        if (dir_len2 < 1.0e-12f) {
            out.overlapping = true;
            out.distance = 0.0f;
            return out;
        }
        const detail::GjkVertex w = make_support(dir);
        // Check progress along search direction.
        float best_dot = -std::numeric_limits<float>::infinity();
        for (int i = 0; i < count; ++i)
            best_dot = std::max(best_dot, simplex[i].p.dot(dir));
        if (w.p.dot(dir) - best_dot <= 1.0e-6f * std::sqrt(dir_len2))
            break;

        if (count < 4)
            simplex[count++] = w;
        else
            simplex[3] = w;

        // Reduce simplex to closest feature to origin.
        if (count == 2) {
            float t = 0.0f;
            const Vec3 cp = detail::closest_point_on_segment({}, simplex[0].p, simplex[1].p, t);
            if (t <= 0.0f) { count = 1; }
            else if (t >= 1.0f) { simplex[0] = simplex[1]; count = 1; }
            dir = -cp;
        } else if (count == 3) {
            float u = 0, v = 0, ww = 0;
            const Vec3 cp = detail::closest_point_on_triangle({}, simplex[0].p, simplex[1].p, simplex[2].p, u, v, ww);
            detail::GjkVertex next[3];
            int nc = 0;
            if (u > 0.0f) next[nc++] = simplex[0];
            if (v > 0.0f) next[nc++] = simplex[1];
            if (ww > 0.0f) next[nc++] = simplex[2];
            for (int i = 0; i < nc; ++i) simplex[i] = next[i];
            count = nc;
            dir = -cp;
        } else if (count == 4) {
            if (detail::point_in_tetrahedron(simplex[0].p, simplex[1].p, simplex[2].p, simplex[3].p)) {
                out.overlapping = true;
                out.distance = 0.0f;
                return out;
            }
            const int faces[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 1}, {1, 3, 2}};
            float best_d2 = std::numeric_limits<float>::infinity();
            Vec3 best_cp{};
            detail::GjkVertex best_s[3];
            int best_c = 1;
            for (int f = 0; f < 4; ++f) {
                float u = 0, v = 0, ww = 0;
                const auto &s0 = simplex[faces[f][0]];
                const auto &s1 = simplex[faces[f][1]];
                const auto &s2 = simplex[faces[f][2]];
                const Vec3 cp = detail::closest_point_on_triangle({}, s0.p, s1.p, s2.p, u, v, ww);
                const float d2 = cp.length_squared();
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_cp = cp;
                    best_c = 0;
                    if (u > 0.0f) best_s[best_c++] = s0;
                    if (v > 0.0f) best_s[best_c++] = s1;
                    if (ww > 0.0f) best_s[best_c++] = s2;
                }
            }
            for (int i = 0; i < best_c; ++i) simplex[i] = best_s[i];
            count = best_c;
            dir = -best_cp;
        }
    }

    // Reconstruct closest points on A and B.
    Vec3 ca{}, cb{};
    if (count == 1) {
        ca = simplex[0].a;
        cb = simplex[0].b;
    } else if (count == 2) {
        float t = 0.0f;
        detail::closest_point_on_segment({}, simplex[0].p, simplex[1].p, t);
        ca = simplex[0].a * (1.0f - t) + simplex[1].a * t;
        cb = simplex[0].b * (1.0f - t) + simplex[1].b * t;
    } else if (count == 3) {
        float u = 0, v = 0, ww = 0;
        detail::closest_point_on_triangle({}, simplex[0].p, simplex[1].p, simplex[2].p, u, v, ww);
        ca = simplex[0].a * u + simplex[1].a * v + simplex[2].a * ww;
        cb = simplex[0].b * u + simplex[1].b * v + simplex[2].b * ww;
    }
    const Vec3 diff = cb - ca;
    const float dist = diff.length();
    out.point_a = ca;
    out.point_b = cb;
    out.distance = dist;
    out.overlapping = dist <= 1.0e-5f;
    out.normal = dist > 1.0e-6f ? (diff / dist) : Vec3::up();
    return out;
}

// ---------------------------------------------------------------------------
// 4-Point Contact Manifold & Feature IDs
// ---------------------------------------------------------------------------

struct ContactPoint {
    Vec3 position{};
    float penetration{0.0f};
    std::uint32_t feature_id{0};
};

struct Manifold {
    Vec3 normal{0.0f, 1.0f, 0.0f}; // From A to B
    int count{0};
    ContactPoint points[4]{};

    void clear() { count = 0; }

    void add_point(const Vec3 &pos, float pen, std::uint32_t feature_id = 0) {
        // Deduplicate near-identical points.
        for (int i = 0; i < count; ++i) {
            if ((points[i].position - pos).length_squared() < 1.0e-6f) {
                if (pen > points[i].penetration) {
                    points[i].position = pos;
                    points[i].penetration = pen;
                    points[i].feature_id = feature_id;
                }
                return;
            }
        }
        if (count < 4) {
            points[count++] = {pos, pen, feature_id};
            return;
        }
        // 5-to-4 reduction: keep deepest point + maximum area quad in normal plane.
        ContactPoint cand[5] = {points[0], points[1], points[2], points[3], {pos, pen, feature_id}};
        int deepest = 0;
        for (int i = 1; i < 5; ++i)
            if (cand[i].penetration > cand[deepest].penetration)
                deepest = i;

        int p1 = deepest;
        int p2 = (p1 + 1) % 5;
        float best_d2 = -1.0f;
        for (int i = 0; i < 5; ++i) {
            if (i == p1) continue;
            const float d2 = (cand[i].position - cand[p1].position).length_squared();
            if (d2 > best_d2) { best_d2 = d2; p2 = i; }
        }
        int p3 = -1;
        float best_area2 = -1.0f;
        const Vec3 e12 = cand[p2].position - cand[p1].position;
        for (int i = 0; i < 5; ++i) {
            if (i == p1 || i == p2) continue;
            const float a2 = e12.cross(cand[i].position - cand[p1].position).length_squared();
            if (a2 > best_area2) { best_area2 = a2; p3 = i; }
        }
        int p4 = -1;
        float best_quad = -1.0f;
        for (int i = 0; i < 5; ++i) {
            if (i == p1 || i == p2 || i == p3) continue;
            const float a1 = (cand[p2].position - cand[p1].position).cross(cand[i].position - cand[p1].position).length();
            const float a2 = (cand[p3].position - cand[p2].position).cross(cand[i].position - cand[p2].position).length();
            const float a3 = (cand[p1].position - cand[p3].position).cross(cand[i].position - cand[p3].position).length();
            const float score = a1 + a2 + a3;
            if (score > best_quad) { best_quad = score; p4 = i; }
        }
        points[0] = cand[p1];
        points[1] = cand[p2];
        points[2] = cand[p3];
        points[3] = cand[p4];
        count = 4;
    }

    void flip() {
        normal = -normal;
    }
};

namespace detail {

// --- Sphere vs Sphere ---
inline Manifold collide_sphere_sphere(const Sphere &a, const Transform &ta,
                                      const Sphere &b, const Transform &tb) {
    Manifold m{};
    const Vec3 delta = tb.position - ta.position;
    const float r = a.radius + b.radius;
    const float d2 = delta.length_squared();
    if (d2 >= r * r)
        return m;
    const float d = std::sqrt(d2);
    m.normal = d > 1.0e-6f ? (delta / d) : Vec3::up();
    const float pen = r - d;
    const Vec3 pt = ta.position + m.normal * (a.radius - pen * 0.5f);
    m.add_point(pt, pen, 1u);
    return m;
}

// --- Sphere vs Box ---
inline Manifold collide_sphere_box(const Sphere &a, const Transform &ta,
                                   const Box &b, const Transform &tb) {
    Manifold m{};
    const Vec3 local = inv_transform_point(tb, ta.position);
    const Vec3 &h = b.half_extents;
    const Vec3 clamped{std::clamp(local.x, -h.x, h.x),
                       std::clamp(local.y, -h.y, h.y),
                       std::clamp(local.z, -h.z, h.z)};
    const Vec3 diff = local - clamped;
    const float d2 = diff.length_squared();
    if (d2 >= a.radius * a.radius)
        return m;

    if (d2 > 1.0e-12f) {
        const float d = std::sqrt(d2);
        const Vec3 local_n = -(diff / d); // from A (sphere) to B (box)
        m.normal = quat_rotate(tb.rotation, local_n).normalized();
        const float pen = a.radius - d;
        const Vec3 pt = transform_point(tb, clamped);
        m.add_point(pt, pen, 2u);
    } else {
        // Sphere center inside box: push out along shallowest axis.
        const float dx = h.x - std::abs(local.x);
        const float dy = h.y - std::abs(local.y);
        const float dz = h.z - std::abs(local.z);
        Vec3 local_n{};
        float pen = 0.0f;
        Vec3 face_pt = local;
        if (dx <= dy && dx <= dz) {
            const float s = local.x >= 0.0f ? 1.0f : -1.0f;
            local_n = {-s, 0.0f, 0.0f};
            face_pt.x = s * h.x;
            pen = dx + a.radius;
        } else if (dy <= dz) {
            const float s = local.y >= 0.0f ? 1.0f : -1.0f;
            local_n = {0.0f, -s, 0.0f};
            face_pt.y = s * h.y;
            pen = dy + a.radius;
        } else {
            const float s = local.z >= 0.0f ? 1.0f : -1.0f;
            local_n = {0.0f, 0.0f, -s};
            face_pt.z = s * h.z;
            pen = dz + a.radius;
        }
        m.normal = quat_rotate(tb.rotation, local_n).normalized();
        m.add_point(transform_point(tb, face_pt), pen, 3u);
    }
    return m;
}

// --- Sphere vs Capsule ---
inline Manifold collide_sphere_capsule(const Sphere &a, const Transform &ta,
                                       const Capsule &b, const Transform &tb) {
    Manifold m{};
    const Vec3 axis = quat_rotate(tb.rotation, Vec3{0.0f, b.half_length, 0.0f});
    const Vec3 p0 = tb.position - axis;
    const Vec3 p1 = tb.position + axis;
    float t = 0.0f;
    const Vec3 closest = closest_point_on_segment(ta.position, p0, p1, t);
    const Vec3 delta = closest - ta.position;
    const float r = a.radius + b.radius;
    const float d2 = delta.length_squared();
    if (d2 >= r * r)
        return m;
    const float d = std::sqrt(d2);
    m.normal = d > 1.0e-6f ? (delta / d) : Vec3::up();
    const float pen = r - d;
    m.add_point(ta.position + m.normal * (a.radius - pen * 0.5f), pen, 4u);
    return m;
}

// --- Capsule vs Capsule (up to 2 points when nearly parallel) ---
inline Manifold collide_capsule_capsule(const Capsule &a, const Transform &ta,
                                        const Capsule &b, const Transform &tb) {
    Manifold m{};
    const Vec3 ax_a = quat_rotate(ta.rotation, Vec3{0.0f, a.half_length, 0.0f});
    const Vec3 ax_b = quat_rotate(tb.rotation, Vec3{0.0f, b.half_length, 0.0f});
    const Vec3 a0 = ta.position - ax_a, a1 = ta.position + ax_a;
    const Vec3 b0 = tb.position - ax_b, b1 = tb.position + ax_b;

    float s = 0.0f, t = 0.0f;
    Vec3 ca{}, cb{};
    closest_points_segments(a0, a1, b0, b1, s, t, ca, cb);
    const Vec3 delta = cb - ca;
    const float r = a.radius + b.radius;
    const float d2 = delta.length_squared();
    if (d2 >= r * r)
        return m;
    const float d = std::sqrt(d2);
    m.normal = d > 1.0e-6f ? (delta / d) : Vec3::up();
    const float pen = r - d;
    m.add_point(ca + m.normal * (a.radius - pen * 0.5f), pen, 10u);

    // If capsules are nearly parallel, test both endpoints of A against B's segment for a 2-point manifold.
    const Vec3 dir_a = quat_rotate(ta.rotation, Vec3::up());
    const Vec3 dir_b = quat_rotate(tb.rotation, Vec3::up());
    if (std::abs(dir_a.dot(dir_b)) > 0.96f && a.half_length > 1.0e-4f) {
        const Vec3 ends[2] = {a0, a1};
        for (int k = 0; k < 2; ++k) {
            float tt = 0.0f;
            const Vec3 cp = closest_point_on_segment(ends[k], b0, b1, tt);
            const Vec3 dd = cp - ends[k];
            const float dd2 = dd.length_squared();
            if (dd2 < r * r) {
                const float pen_k = r - std::sqrt(dd2);
                m.add_point(ends[k] + m.normal * (a.radius - pen_k * 0.5f), pen_k, 11u + static_cast<std::uint32_t>(k));
            }
        }
    }
    return m;
}

// --- Capsule vs Box (1 or 2 contact points) ---
inline Manifold collide_capsule_box(const Capsule &a, const Transform &ta,
                                    const Box &b, const Transform &tb) {
    Manifold m{};
    const Vec3 ax = quat_rotate(ta.rotation, Vec3{0.0f, a.half_length, 0.0f});
    const Vec3 p0_local = inv_transform_point(tb, ta.position - ax);
    const Vec3 p1_local = inv_transform_point(tb, ta.position + ax);
    const Vec3 &h = b.half_extents;

    // Sample candidate points along the capsule segment (endpoints + closest-axis samples).
    float best_pen = -1.0f;
    Vec3 best_local_n = Vec3::up();
    auto eval_pt = [&](const Vec3 &p, Vec3 &out_face, Vec3 &out_n, float &out_pen) -> bool {
        const Vec3 clamped{std::clamp(p.x, -h.x, h.x),
                           std::clamp(p.y, -h.y, h.y),
                           std::clamp(p.z, -h.z, h.z)};
        const Vec3 diff = p - clamped;
        const float d2 = diff.length_squared();
        if (d2 >= a.radius * a.radius)
            return false;
        if (d2 > 1.0e-12f) {
            const float d = std::sqrt(d2);
            out_n = -(diff / d);
            out_pen = a.radius - d;
            out_face = clamped;
        } else {
            const float dx = h.x - std::abs(p.x);
            const float dy = h.y - std::abs(p.y);
            const float dz = h.z - std::abs(p.z);
            out_face = p;
            if (dx <= dy && dx <= dz) {
                const float s = p.x >= 0.0f ? 1.0f : -1.0f;
                out_n = {-s, 0.0f, 0.0f};
                out_face.x = s * h.x;
                out_pen = dx + a.radius;
            } else if (dy <= dz) {
                const float s = p.y >= 0.0f ? 1.0f : -1.0f;
                out_n = {0.0f, -s, 0.0f};
                out_face.y = s * h.y;
                out_pen = dy + a.radius;
            } else {
                const float s = p.z >= 0.0f ? 1.0f : -1.0f;
                out_n = {0.0f, 0.0f, -s};
                out_face.z = s * h.z;
                out_pen = dz + a.radius;
            }
        }
        return true;
    };

    // Refine closest point on segment to box via golden-section / 5-sample + endpoints.
    constexpr int kSamples = 5;
    float best_t = 0.5f;
    for (int i = 0; i <= kSamples; ++i) {
        const float t = static_cast<float>(i) / static_cast<float>(kSamples);
        const Vec3 p = p0_local + (p1_local - p0_local) * t;
        Vec3 fp{}, ln{};
        float pen = 0.0f;
        if (eval_pt(p, fp, ln, pen) && pen > best_pen) {
            best_pen = pen;
            best_local_n = ln;
            best_t = t;
        }
    }
    // Local refinement around best_t.
    float lo = std::max(0.0f, best_t - 0.2f);
    float hi = std::min(1.0f, best_t + 0.2f);
    for (int iter = 0; iter < 6; ++iter) {
        const float m1 = lo + (hi - lo) * 0.333f;
        const float m2 = lo + (hi - lo) * 0.667f;
        auto score = [&](float t) {
            const Vec3 p = p0_local + (p1_local - p0_local) * t;
            const Vec3 c{std::clamp(p.x, -h.x, h.x), std::clamp(p.y, -h.y, h.y), std::clamp(p.z, -h.z, h.z)};
            return (p - c).length_squared();
        };
        if (score(m1) < score(m2)) hi = m2;
        else lo = m1;
    }
    const float mid_t = 0.5f * (lo + hi);
    Vec3 mid_face{}, mid_n{};
    float mid_pen = 0.0f;
    if (eval_pt(p0_local + (p1_local - p0_local) * mid_t, mid_face, mid_n, mid_pen) && mid_pen > best_pen) {
        best_pen = mid_pen;
        best_local_n = mid_n;
    }
    if (best_pen < 0.0f)
        return m;

    m.normal = quat_rotate(tb.rotation, best_local_n).normalized();

    // Collect up to 2 points (endpoints if both penetrate along normal, else deepest mid point).
    Vec3 f0{}, n0{}, f1{}, n1{};
    float pen0 = 0.0f, pen1 = 0.0f;
    const bool hit0 = eval_pt(p0_local, f0, n0, pen0) && n0.dot(best_local_n) > 0.7f;
    const bool hit1 = eval_pt(p1_local, f1, n1, pen1) && n1.dot(best_local_n) > 0.7f;
    if (hit0) m.add_point(transform_point(tb, f0), pen0, 20u);
    if (hit1) m.add_point(transform_point(tb, f1), pen1, 21u);
    if (m.count == 0) {
        Vec3 fp{}, ln{};
        float pen = 0.0f;
        if (eval_pt(p0_local + (p1_local - p0_local) * mid_t, fp, ln, pen))
            m.add_point(transform_point(tb, fp), pen, 22u);
    }
    return m;
}

// --- Box vs Box: Full 15-axis SAT + Sutherland-Hodgman Face Clipping -> 4-point Manifold ---
struct ClipVertex {
    Vec3 pos{};
    std::uint32_t feature_id{0};
};

inline void clip_polygon_against_plane(const std::vector<ClipVertex> &in,
                                       const Vec3 &plane_n, float plane_d,
                                       std::uint32_t clip_tag,
                                       std::vector<ClipVertex> &out) {
    out.clear();
    if (in.empty())
        return;
    const std::size_t n = in.size();
    for (std::size_t i = 0; i < n; ++i) {
        const ClipVertex &a = in[i];
        const ClipVertex &b = in[(i + 1) % n];
        const float da = plane_n.dot(a.pos) - plane_d;
        const float db = plane_n.dot(b.pos) - plane_d;
        const bool in_a = da <= 0.0f;
        const bool in_b = db <= 0.0f;
        if (in_a && in_b) {
            out.push_back(b);
        } else if (in_a && !in_b) {
            const float t = da / std::min(da - db, -1.0e-12f);
            out.push_back({a.pos + (b.pos - a.pos) * std::clamp(t, 0.0f, 1.0f),
                           (a.feature_id * 31u) ^ clip_tag});
        } else if (!in_a && in_b) {
            const float t = da / std::max(da - db, 1.0e-12f);
            out.push_back({a.pos + (b.pos - a.pos) * std::clamp(t, 0.0f, 1.0f),
                           (b.feature_id * 31u) ^ clip_tag});
            out.push_back(b);
        }
    }
}

inline Manifold collide_box_box(const Box &a, const Transform &ta,
                                const Box &b, const Transform &tb) {
    Manifold m{};
    const Mat3 ra = ta.rotation.normalized().to_mat3();
    const Mat3 rb = tb.rotation.normalized().to_mat3();
    const Vec3 axes_a[3] = {
        {ra.m[0][0], ra.m[1][0], ra.m[2][0]},
        {ra.m[0][1], ra.m[1][1], ra.m[2][1]},
        {ra.m[0][2], ra.m[1][2], ra.m[2][2]},
    };
    const Vec3 axes_b[3] = {
        {rb.m[0][0], rb.m[1][0], rb.m[2][0]},
        {rb.m[0][1], rb.m[1][1], rb.m[2][1]},
        {rb.m[0][2], rb.m[1][2], rb.m[2][2]},
    };
    const Vec3 &ha = a.half_extents;
    const Vec3 &hb = b.half_extents;
    const Vec3 center_diff = tb.position - ta.position;

    auto proj_radius = [](const Vec3 &axis, const Vec3 axes[3], const Vec3 &h) {
        return std::abs(axis.dot(axes[0])) * h.x +
               std::abs(axis.dot(axes[1])) * h.y +
               std::abs(axis.dot(axes[2])) * h.z;
    };

    float best_pen = std::numeric_limits<float>::infinity();
    Vec3 best_axis = Vec3::up();
    int best_code = -1; // 0..2: face of A, 3..5: face of B, 6..14: edge-edge

    // Bias slightly toward face axes over edge-edge axes for stable stacking.
    constexpr float kFaceBias = 0.995f;

    for (int i = 0; i < 3; ++i) {
        const Vec3 axis = axes_a[i];
        const float dist = std::abs(center_diff.dot(axis));
        const float overlap = ha[static_cast<std::size_t>(i)] + proj_radius(axis, axes_b, hb) - dist;
        if (overlap <= 0.0f) return m;
        if (overlap < best_pen) {
            best_pen = overlap;
            best_axis = axis;
            best_code = i;
        }
    }
    for (int i = 0; i < 3; ++i) {
        const Vec3 axis = axes_b[i];
        const float dist = std::abs(center_diff.dot(axis));
        const float overlap = proj_radius(axis, axes_a, ha) + hb[static_cast<std::size_t>(i)] - dist;
        if (overlap <= 0.0f) return m;
        if (overlap < best_pen) {
            best_pen = overlap;
            best_axis = axis;
            best_code = 3 + i;
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Vec3 axis = axes_a[i].cross(axes_b[j]);
            const float len2 = axis.length_squared();
            if (len2 < 1.0e-8f) continue;
            axis /= std::sqrt(len2);
            const float dist = std::abs(center_diff.dot(axis));
            const float overlap = proj_radius(axis, axes_a, ha) + proj_radius(axis, axes_b, hb) - dist;
            if (overlap <= 0.0f) return m;
            if (overlap < best_pen * kFaceBias) {
                best_pen = overlap;
                best_axis = axis;
                best_code = 6 + i * 3 + j;
            }
        }
    }

    // Orient normal from A to B.
    if (best_axis.dot(center_diff) < 0.0f)
        best_axis = -best_axis;
    m.normal = best_axis;

    // Edge-edge contact: compute closest points between the two supporting edges.
    if (best_code >= 6) {
        const int ea = (best_code - 6) / 3;
        const int eb = (best_code - 6) % 3;
        Vec3 pt_a = ta.position;
        for (int k = 0; k < 3; ++k) {
            if (k == ea) continue;
            const float s = axes_a[k].dot(best_axis) >= 0.0f ? 1.0f : -1.0f;
            pt_a += axes_a[k] * (s * ha[static_cast<std::size_t>(k)]);
        }
        Vec3 pt_b = tb.position;
        for (int k = 0; k < 3; ++k) {
            if (k == eb) continue;
            const float s = axes_b[k].dot(best_axis) >= 0.0f ? -1.0f : 1.0f;
            pt_b += axes_b[k] * (s * hb[static_cast<std::size_t>(k)]);
        }
        const Vec3 a0 = pt_a - axes_a[ea] * ha[static_cast<std::size_t>(ea)];
        const Vec3 a1 = pt_a + axes_a[ea] * ha[static_cast<std::size_t>(ea)];
        const Vec3 b0 = pt_b - axes_b[eb] * hb[static_cast<std::size_t>(eb)];
        const Vec3 b1 = pt_b + axes_b[eb] * hb[static_cast<std::size_t>(eb)];
        float s = 0.0f, t = 0.0f;
        Vec3 ca{}, cb{};
        closest_points_segments(a0, a1, b0, b1, s, t, ca, cb);
        m.add_point((ca + cb) * 0.5f, best_pen, static_cast<std::uint32_t>(100 + best_code));
        return m;
    }

    // Face-face / face-edge / face-vertex contact: Sutherland-Hodgman polygon clipping.
    const bool ref_is_a = best_code < 3;
    const Vec3 *ref_axes = ref_is_a ? axes_a : axes_b;
    const Vec3 *inc_axes = ref_is_a ? axes_b : axes_a;
    const Vec3 &ref_h = ref_is_a ? ha : hb;
    const Vec3 &inc_h = ref_is_a ? hb : ha;
    const Vec3 &ref_pos = ref_is_a ? ta.position : tb.position;
    const Vec3 &inc_pos = ref_is_a ? tb.position : ta.position;
    const int ref_idx = ref_is_a ? best_code : (best_code - 3);
    const Vec3 ref_n = ref_is_a ? best_axis : -best_axis; // outward normal of reference face

    // Find most anti-parallel face on incident box.
    int inc_idx = 0;
    float min_dot = std::numeric_limits<float>::infinity();
    float inc_sign = 1.0f;
    for (int i = 0; i < 3; ++i) {
        const float d = inc_axes[i].dot(ref_n);
        if (d < min_dot) { min_dot = d; inc_idx = i; inc_sign = 1.0f; }
        if (-d < min_dot) { min_dot = -d; inc_idx = i; inc_sign = -1.0f; }
    }

    const int u_inc = (inc_idx + 1) % 3;
    const int v_inc = (inc_idx + 2) % 3;
    const Vec3 inc_center = inc_pos + inc_axes[inc_idx] * (inc_sign * inc_h[static_cast<std::size_t>(inc_idx)]);
    const Vec3 du = inc_axes[u_inc] * inc_h[static_cast<std::size_t>(u_inc)];
    const Vec3 dv = inc_axes[v_inc] * inc_h[static_cast<std::size_t>(v_inc)];

    std::vector<ClipVertex> poly = {
        {inc_center - du - dv, static_cast<std::uint32_t>((best_code << 8) | (inc_idx << 4) | 0)},
        {inc_center + du - dv, static_cast<std::uint32_t>((best_code << 8) | (inc_idx << 4) | 1)},
        {inc_center + du + dv, static_cast<std::uint32_t>((best_code << 8) | (inc_idx << 4) | 2)},
        {inc_center - du + dv, static_cast<std::uint32_t>((best_code << 8) | (inc_idx << 4) | 3)},
    };
    std::vector<ClipVertex> scratch;

    const int u_ref = (ref_idx + 1) % 3;
    const int v_ref = (ref_idx + 2) % 3;
    const Vec3 ref_u = ref_axes[u_ref];
    const Vec3 ref_v = ref_axes[v_ref];
    const float ref_hu = ref_h[static_cast<std::size_t>(u_ref)];
    const float ref_hv = ref_h[static_cast<std::size_t>(v_ref)];

    clip_polygon_against_plane(poly, ref_u, ref_u.dot(ref_pos) + ref_hu, 1u, scratch);
    clip_polygon_against_plane(scratch, -ref_u, (-ref_u).dot(ref_pos) + ref_hu, 2u, poly);
    clip_polygon_against_plane(poly, ref_v, ref_v.dot(ref_pos) + ref_hv, 3u, scratch);
    clip_polygon_against_plane(scratch, -ref_v, (-ref_v).dot(ref_pos) + ref_hv, 4u, poly);

    const float ref_plane_d = ref_n.dot(ref_pos) + ref_h[static_cast<std::size_t>(ref_idx)];
    for (const auto &cv : poly) {
        const float sep = ref_n.dot(cv.pos) - ref_plane_d;
        if (sep <= 1.0e-4f) {
            const float pen = std::max(0.0f, -sep);
            // Project contact point onto reference face midpoint for balanced lever arms.
            const Vec3 pt = cv.pos - ref_n * (sep * 0.5f);
            m.add_point(pt, pen, cv.feature_id);
        }
    }
    if (m.count == 0) {
        // Fallback single support point if numerical clipping dropped all vertices.
        const float rb_rad = proj_radius(best_axis, axes_b, hb);
        m.add_point(tb.position - best_axis * rb_rad, best_pen, static_cast<std::uint32_t>(best_code));
    }
    return m;
}

// --- Generic Convex vs Convex: 3D GJK + EPA ---
inline Manifold collide_convex_gjk_epa(const Shape &shape_a, const Transform &ta,
                                       const Shape &shape_b, const Transform &tb) {
    Manifold m{};
    auto make_support = [&](const Vec3 &d) -> GjkVertex {
        const Vec3 sa = support_world(shape_a, ta, d);
        const Vec3 sb = support_world(shape_b, tb, -d);
        return {sa - sb, sa, sb};
    };

    // GJK intersection test to get enclosing tetrahedron.
    GjkVertex simplex[4];
    int count = 0;
    Vec3 dir = tb.position - ta.position;
    if (dir.length_squared() < 1.0e-12f) dir = Vec3{1.0f, 0.0f, 0.0f};

    simplex[count++] = make_support(dir);
    dir = -simplex[0].p;

    bool hit = false;
    for (int iter = 0; iter < 32; ++iter) {
        if (dir.length_squared() < 1.0e-12f) { hit = true; break; }
        const GjkVertex a = make_support(dir);
        if (a.p.dot(dir) < 0.0f) return m; // separated
        simplex[count++] = a;

        if (count == 2) {
            const Vec3 ab = simplex[0].p - simplex[1].p;
            const Vec3 ao = -simplex[1].p;
            dir = ab.cross(ao).cross(ab);
            if (dir.length_squared() < 1.0e-12f) {
                Vec3 t1{}, t2{};
                build_tangent_basis(ab.normalized(), t1, t2);
                dir = t1;
            }
        } else if (count == 3) {
            const Vec3 a0 = simplex[2].p, b0 = simplex[1].p, c0 = simplex[0].p;
            const Vec3 ab = b0 - a0, ac = c0 - a0, ao = -a0;
            const Vec3 abc = ab.cross(ac);
            if (abc.cross(ac).dot(ao) > 0.0f) {
                simplex[1] = simplex[2]; count = 2;
                dir = ac.cross(ao).cross(ac);
            } else if (ab.cross(abc).dot(ao) > 0.0f) {
                simplex[0] = simplex[2]; count = 2;
                dir = ab.cross(ao).cross(ab);
            } else {
                if (abc.dot(ao) > 0.0f) {
                    dir = abc;
                } else {
                    std::swap(simplex[0], simplex[1]);
                    dir = -abc;
                }
            }
        } else if (count == 4) {
            const Vec3 a0 = simplex[3].p, b0 = simplex[2].p, c0 = simplex[1].p, d0 = simplex[0].p;
            const Vec3 ab = b0 - a0, ac = c0 - a0, ad = d0 - a0, ao = -a0;
            const Vec3 abc = ab.cross(ac);
            const Vec3 acd = ac.cross(ad);
            const Vec3 adb = ad.cross(ab);
            if (abc.dot(ao) > 0.0f) {
                simplex[0] = simplex[1]; simplex[1] = simplex[2]; simplex[2] = simplex[3]; count = 3;
                dir = abc;
            } else if (acd.dot(ao) > 0.0f) {
                simplex[2] = simplex[3]; count = 3;
                dir = acd;
            } else if (adb.dot(ao) > 0.0f) {
                simplex[1] = simplex[2]; simplex[2] = simplex[3]; count = 3;
                dir = adb;
            } else {
                hit = true;
                break;
            }
        }
    }
    if (!hit) return m;

    // Ensure 4 non-degenerate vertices for EPA.
    const Vec3 fallback_dirs[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    int fd = 0;
    while (count < 4 && fd < 6) {
        const GjkVertex v = make_support(fallback_dirs[fd++]);
        bool dup = false;
        for (int i = 0; i < count; ++i)
            if ((simplex[i].p - v.p).length_squared() < 1.0e-8f) dup = true;
        if (!dup) simplex[count++] = v;
    }
    if (count < 4) return m;

    // EPA polytope expansion.
    std::vector<GjkVertex> verts(simplex, simplex + 4);
    struct EpaFace { int i0, i1, i2; Vec3 normal; float dist; };
    std::vector<EpaFace> faces;
    auto make_face = [&](int i0, int i1, int i2) -> EpaFace {
        const Vec3 &a0 = verts[static_cast<std::size_t>(i0)].p;
        const Vec3 &b0 = verts[static_cast<std::size_t>(i1)].p;
        const Vec3 &c0 = verts[static_cast<std::size_t>(i2)].p;
        Vec3 n = (b0 - a0).cross(c0 - a0);
        const float l = n.length();
        if (l > 1.0e-12f) n /= l;
        else n = Vec3::up();
        float d = n.dot(a0);
        if (d < 0.0f) {
            std::swap(i1, i2);
            n = -n;
            d = -d;
        }
        return {i0, i1, i2, n, d};
    };
    faces.push_back(make_face(0, 1, 2));
    faces.push_back(make_face(0, 2, 3));
    faces.push_back(make_face(0, 3, 1));
    faces.push_back(make_face(1, 3, 2));

    int best_f = 0;
    for (int iter = 0; iter < 32; ++iter) {
        best_f = 0;
        for (std::size_t i = 1; i < faces.size(); ++i)
            if (faces[i].dist < faces[static_cast<std::size_t>(best_f)].dist)
                best_f = static_cast<int>(i);
        const EpaFace bf = faces[static_cast<std::size_t>(best_f)];
        const GjkVertex w = make_support(bf.normal);
        const float wd = w.p.dot(bf.normal);
        if (wd - bf.dist < 1.0e-4f || verts.size() >= 64)
            break;

        const int new_idx = static_cast<int>(verts.size());
        verts.push_back(w);
        std::vector<std::pair<int, int>> horizon;
        auto add_edge = [&](int u, int v) {
            for (auto it = horizon.begin(); it != horizon.end(); ++it) {
                if (it->first == v && it->second == u) {
                    horizon.erase(it);
                    return;
                }
            }
            horizon.emplace_back(u, v);
        };
        for (std::size_t i = 0; i < faces.size();) {
            if (faces[i].normal.dot(w.p - verts[static_cast<std::size_t>(faces[i].i0)].p) > 0.0f) {
                add_edge(faces[i].i0, faces[i].i1);
                add_edge(faces[i].i1, faces[i].i2);
                add_edge(faces[i].i2, faces[i].i0);
                faces[i] = faces.back();
                faces.pop_back();
            } else {
                ++i;
            }
        }
        for (const auto &[u, v] : horizon)
            faces.push_back(make_face(u, v, new_idx));
        if (faces.empty())
            return m;
    }

    const EpaFace &bf = faces[static_cast<std::size_t>(best_f)];
    const auto &v0 = verts[static_cast<std::size_t>(bf.i0)];
    const auto &v1 = verts[static_cast<std::size_t>(bf.i1)];
    const auto &v2 = verts[static_cast<std::size_t>(bf.i2)];
    float u = 0, v = 0, ww = 0;
    closest_point_on_triangle(bf.normal * bf.dist, v0.p, v1.p, v2.p, u, v, ww);
    const Vec3 pa = v0.a * u + v1.a * v + v2.a * ww;
    const Vec3 pb = v0.b * u + v1.b * v + v2.b * ww;

    // EPA normal on A - B points from B to A, so normal from A to B is -bf.normal.
    m.normal = -bf.normal;
    if (m.normal.dot(tb.position - ta.position) < 0.0f && bf.dist < 1.0e-5f)
        m.normal = -m.normal;
    m.add_point((pa + pb) * 0.5f, std::max(0.0f, bf.dist), 200u);
    return m;
}

// --- Any Convex Shape vs Triangle Mesh (BVH + Internal Edge Normal Clamping) ---
inline Manifold collide_shape_mesh(const Shape &shape_a, const Transform &ta,
                                   const Mesh &mesh, const Transform &tb) {
    Manifold m{};
    if (mesh.bvh.empty())
        return m;

    // Transform A's world AABB into mesh local space.
    const AABB world_aabb = compute_aabb(shape_a, ta);
    const Vec3 wc = world_aabb.center();
    const Vec3 wh = world_aabb.half_extents();
    const Mat3 R_inv = tb.rotation.normalized().conjugate().to_mat3();
    const Vec3 lc = R_inv * (wc - tb.position);
    const Vec3 lext{
        std::abs(R_inv.m[0][0]) * wh.x + std::abs(R_inv.m[0][1]) * wh.y + std::abs(R_inv.m[0][2]) * wh.z,
        std::abs(R_inv.m[1][0]) * wh.x + std::abs(R_inv.m[1][1]) * wh.y + std::abs(R_inv.m[1][2]) * wh.z,
        std::abs(R_inv.m[2][0]) * wh.x + std::abs(R_inv.m[2][1]) * wh.y + std::abs(R_inv.m[2][2]) * wh.z,
    };
    const AABB local_query{lc - lext, lc + lext};

    const Transform rel_ta{inv_transform_point(tb, ta.position),
                           (tb.rotation.conjugate() * ta.rotation).normalized()};

    Vec3 best_local_normal{0.0f, -1.0f, 0.0f};
    float best_pen = -1.0f;
    struct TriHit { Vec3 local_pt; Vec3 local_n; float pen; std::uint32_t fid; };
    std::vector<TriHit> hits;

    mesh.query_local_aabb(local_query, [&](int ti) {
        const auto &tri = mesh.triangles[static_cast<std::size_t>(ti)];
        if (tri.i0 >= mesh.vertices.size() || tri.i1 >= mesh.vertices.size() || tri.i2 >= mesh.vertices.size())
            return;
        const Vec3 &v0 = mesh.vertices[tri.i0];
        const Vec3 &v1 = mesh.vertices[tri.i1];
        const Vec3 &v2 = mesh.vertices[tri.i2];
        const Vec3 &tri_n = mesh.tri_normals[static_cast<std::size_t>(ti)];

        if (const auto *sph = std::get_if<Sphere>(&shape_a)) {
            float u = 0, v = 0, w = 0;
            const Vec3 cp = closest_point_on_triangle(rel_ta.position, v0, v1, v2, u, v, w);
            const Vec3 diff = rel_ta.position - cp;
            const float d2 = diff.length_squared();
            if (d2 >= sph->radius * sph->radius)
                return;
            const float d = std::sqrt(d2);
            Vec3 n_out = d > 1.0e-6f ? (diff / d) : tri_n;
            // Internal-edge ghost collision clamping: if contact is on a shared flat edge, snap to tri_n.
            const bool on_edge = (u <= 1.0e-4f || v <= 1.0e-4f || w <= 1.0e-4f);
            if (on_edge) {
                const int e_idx = (w <= 1.0e-4f) ? 0 : (u <= 1.0e-4f ? 1 : 2);
                const int nbr = mesh.edge_neighbors[static_cast<std::size_t>(ti)][static_cast<std::size_t>(e_idx)];
                if (nbr >= 0 && mesh.tri_normals[static_cast<std::size_t>(nbr)].dot(tri_n) > 0.9f) {
                    if (n_out.dot(tri_n) > 0.0f)
                        n_out = tri_n;
                }
            }
            const float pen = sph->radius - d;
            // Normal from A (sphere) to B (mesh) is -n_out.
            hits.push_back({cp, -n_out, pen, static_cast<std::uint32_t>(500 + ti)});
            if (pen > best_pen) { best_pen = pen; best_local_normal = -n_out; }
        } else {
            // General convex/box/capsule vs triangle via GJK+EPA on a thin triangle convex.
            Convex tri_cv({v0, v1, v2});
            const Manifold tm = collide_convex_gjk_epa(shape_a, rel_ta, Shape{tri_cv}, Transform::identity());
            if (tm.count > 0) {
                Vec3 n_ab = tm.normal;
                // Internal-edge stabilization: align near-face normal with triangle face normal.
                if (std::abs(n_ab.dot(tri_n)) > 0.85f)
                    n_ab = (n_ab.dot(tri_n) >= 0.0f) ? tri_n : -tri_n;
                for (int k = 0; k < tm.count; ++k) {
                    hits.push_back({tm.points[k].position, n_ab, tm.points[k].penetration,
                                    static_cast<std::uint32_t>(500 + ti * 4 + k)});
                    if (tm.points[k].penetration > best_pen) {
                        best_pen = tm.points[k].penetration;
                        best_local_normal = n_ab;
                    }
                }
            }
        }
    });

    if (hits.empty())
        return m;

    m.normal = quat_rotate(tb.rotation, best_local_normal).normalized();
    for (const auto &h : hits) {
        if (h.local_n.dot(best_local_normal) > 0.7f) {
            m.add_point(transform_point(tb, h.local_pt), h.pen, h.fid);
        }
    }
    return m;
}

} // namespace detail

// Unified narrow-phase entry point: returns a 0..4-point Manifold with normal from A to B.
inline Manifold collide(const Shape &a, const Transform &ta,
                        const Shape &b, const Transform &tb) {
    if (const auto *sa = std::get_if<Sphere>(&a)) {
        if (const auto *sb = std::get_if<Sphere>(&b))
            return detail::collide_sphere_sphere(*sa, ta, *sb, tb);
        if (const auto *bb = std::get_if<Box>(&b))
            return detail::collide_sphere_box(*sa, ta, *bb, tb);
        if (const auto *cb = std::get_if<Capsule>(&b))
            return detail::collide_sphere_capsule(*sa, ta, *cb, tb);
        if (const auto *mb = std::get_if<Mesh>(&b))
            return detail::collide_shape_mesh(a, ta, *mb, tb);
        return detail::collide_convex_gjk_epa(a, ta, b, tb);
    }
    if (const auto *ba = std::get_if<Box>(&a)) {
        if (const auto *sb = std::get_if<Sphere>(&b)) {
            Manifold m = detail::collide_sphere_box(*sb, tb, *ba, ta);
            m.flip();
            return m;
        }
        if (const auto *bb = std::get_if<Box>(&b))
            return detail::collide_box_box(*ba, ta, *bb, tb);
        if (const auto *cb = std::get_if<Capsule>(&b)) {
            Manifold m = detail::collide_capsule_box(*cb, tb, *ba, ta);
            m.flip();
            return m;
        }
        if (const auto *mb = std::get_if<Mesh>(&b))
            return detail::collide_shape_mesh(a, ta, *mb, tb);
        return detail::collide_convex_gjk_epa(a, ta, b, tb);
    }
    if (const auto *ca = std::get_if<Capsule>(&a)) {
        if (const auto *sb = std::get_if<Sphere>(&b)) {
            Manifold m = detail::collide_sphere_capsule(*sb, tb, *ca, ta);
            m.flip();
            return m;
        }
        if (const auto *bb = std::get_if<Box>(&b))
            return detail::collide_capsule_box(*ca, ta, *bb, tb);
        if (const auto *cb = std::get_if<Capsule>(&b))
            return detail::collide_capsule_capsule(*ca, ta, *cb, tb);
        if (const auto *mb = std::get_if<Mesh>(&b))
            return detail::collide_shape_mesh(a, ta, *mb, tb);
        return detail::collide_convex_gjk_epa(a, ta, b, tb);
    }
    if (const auto *ma = std::get_if<Mesh>(&a)) {
        if (std::holds_alternative<Mesh>(b))
            return {}; // Mesh-vs-mesh static pairs do not collide.
        Manifold m = detail::collide_shape_mesh(b, tb, *ma, ta);
        m.flip();
        return m;
    }
    // Convex vs anything
    if (const auto *mb = std::get_if<Mesh>(&b))
        return detail::collide_shape_mesh(a, ta, *mb, tb);
    return detail::collide_convex_gjk_epa(a, ta, b, tb);
}

} // namespace butter::physics3d
