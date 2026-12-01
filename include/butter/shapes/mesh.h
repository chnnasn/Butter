#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

#include "butter/shapes/collider.h"

namespace butter {

// A lightweight indexed triangle mesh collider with a lazy internal AABB BVH.
// It is typically used as a static surface (the narrow phase is triangle based),
// but can also be attached to a dynamic body; it is intentionally not a
// rendering mesh.
class MeshCollider : public Collider {
public:
    struct Triangle {
        std::uint32_t a{0};
        std::uint32_t b{0};
        std::uint32_t c{0};
    };

    struct BvhNode {
        math::AABB bounds{};
        std::uint32_t left_or_first{0};
        std::uint32_t right_or_count{0};
        bool is_leaf{true};
    };

    MeshCollider() = default;
    MeshCollider(std::vector<math::Vec3> vertices,
                 std::vector<Triangle> triangles)
        : vertices_(std::move(vertices)), triangles_(std::move(triangles)) {}

    Type type() const override { return Type::Mesh; }

    MeshCollider& set_vertices(std::vector<math::Vec3> vertices) {
        vertices_ = std::move(vertices);
        invalidate_bvh();
        return *this;
    }
    MeshCollider& set_triangles(std::vector<Triangle> triangles) {
        triangles_ = std::move(triangles);
        invalidate_bvh();
        return *this;
    }
    MeshCollider& add_triangle(std::uint32_t a, std::uint32_t b,
                               std::uint32_t c) {
        triangles_.push_back({a, b, c});
        invalidate_bvh();
        return *this;
    }

    const std::vector<math::Vec3>& vertices() const { return vertices_; }
    const std::vector<Triangle>& triangles() const { return triangles_; }

    std::size_t bvh_node_count() const {
        ensure_bvh();
        return bvh_nodes_.size();
    }

    math::AABB local_bounds() const {
        ensure_bvh();
        return local_bounds_;
    }

    // Query every valid triangle whose local-space AABB overlaps `query`.
    // Visitor may return void or bool (returning false stops traversal early).
    template <class Visitor>
    void query_local_aabb(const math::AABB& query, Visitor&& visit) const {
        ensure_bvh();
        if (bvh_nodes_.empty() || query.is_empty()) return;
        std::uint32_t fixed_stack[64];
        std::size_t top = 0;
        std::vector<std::uint32_t> overflow;
        auto push = [&](std::uint32_t idx) {
            if (top < 64) fixed_stack[top++] = idx;
            else overflow.push_back(idx);
        };
        auto empty = [&]() { return top == 0 && overflow.empty(); };
        auto pop = [&]() {
            if (!overflow.empty()) {
                const std::uint32_t v = overflow.back();
                overflow.pop_back();
                return v;
            }
            return fixed_stack[--top];
        };
        push(0);
        while (!empty()) {
            const BvhNode& node = bvh_nodes_[pop()];
            if (!node.bounds.overlaps(query)) continue;
            if (node.is_leaf) {
                const std::uint32_t end = node.left_or_first + node.right_or_count;
                for (std::uint32_t i = node.left_or_first; i < end; ++i) {
                    const std::uint32_t tri_index = bvh_tri_indices_[i];
                    if constexpr (std::is_convertible_v<decltype(visit(tri_index)), bool>) {
                        if (!visit(tri_index)) return;
                    } else {
                        visit(tri_index);
                    }
                }
            } else {
                push(node.right_or_count);
                push(node.left_or_first);
            }
        }
    }

    // BVH-accelerated local-space raycast against all mesh triangles.
    bool raycast_local(const math::Vec3& origin, const math::Vec3& direction,
                       float max_distance, float& out_t, math::Vec3& out_normal) const {
        ensure_bvh();
        if (bvh_nodes_.empty()) return false;
        auto ray_box = [&](const math::AABB& box) -> float {
            float lo_t = 0.0f;
            float hi_t = max_distance;
            for (int axis = 0; axis < 3; ++axis) {
                const float o = origin[axis];
                const float d = direction[axis];
                if (std::abs(d) < 1.0e-8f) {
                    if (o < box.min[axis] || o > box.max[axis])
                        return std::numeric_limits<float>::infinity();
                    continue;
                }
                float t1 = (box.min[axis] - o) / d;
                float t2 = (box.max[axis] - o) / d;
                if (t1 > t2) std::swap(t1, t2);
                lo_t = std::max(lo_t, t1);
                hi_t = std::min(hi_t, t2);
                if (lo_t > hi_t) return std::numeric_limits<float>::infinity();
            }
            return std::max(0.0f, lo_t);
        };

        bool hit = false;
        float best_t = max_distance;
        math::Vec3 best_normal{0, 1, 0};

        std::uint32_t fixed_stack[64];
        std::size_t top = 0;
        std::vector<std::uint32_t> overflow;
        auto push = [&](std::uint32_t idx) {
            if (top < 64) fixed_stack[top++] = idx;
            else overflow.push_back(idx);
        };
        auto empty = [&]() { return top == 0 && overflow.empty(); };
        auto pop = [&]() {
            if (!overflow.empty()) {
                const std::uint32_t v = overflow.back();
                overflow.pop_back();
                return v;
            }
            return fixed_stack[--top];
        };

        if (ray_box(bvh_nodes_[0].bounds) > best_t) return false;
        push(0);
        while (!empty()) {
            const BvhNode& node = bvh_nodes_[pop()];
            if (ray_box(node.bounds) > best_t) continue;
            if (node.is_leaf) {
                const std::uint32_t end = node.left_or_first + node.right_or_count;
                for (std::uint32_t i = node.left_or_first; i < end; ++i) {
                    const Triangle& tri = triangles_[bvh_tri_indices_[i]];
                    const math::Vec3& v0 = vertices_[tri.a];
                    const math::Vec3& v1 = vertices_[tri.b];
                    const math::Vec3& v2 = vertices_[tri.c];
                    const math::Vec3 e1 = v1 - v0;
                    const math::Vec3 e2 = v2 - v0;
                    const math::Vec3 pvec = direction.cross(e2);
                    const float det = e1.dot(pvec);
                    if (std::abs(det) < 1.0e-9f) continue;
                    const float inv_det = 1.0f / det;
                    const math::Vec3 tvec = origin - v0;
                    const float u = tvec.dot(pvec) * inv_det;
                    if (u < -1.0e-6f || u > 1.0f + 1.0e-6f) continue;
                    const math::Vec3 qvec = tvec.cross(e1);
                    const float v = direction.dot(qvec) * inv_det;
                    if (v < -1.0e-6f || u + v > 1.0f + 1.0e-6f) continue;
                    const float t = e2.dot(qvec) * inv_det;
                    if (t >= 0.0f && t < best_t) {
                        best_t = t;
                        math::Vec3 n = e1.cross(e2).normalized();
                        if (n.dot(direction) > 0.0f) n = -n;
                        best_normal = n;
                        hit = true;
                    }
                }
            } else {
                const std::uint32_t l = node.left_or_first;
                const std::uint32_t r = node.right_or_count;
                const float dl = ray_box(bvh_nodes_[l].bounds);
                const float dr = ray_box(bvh_nodes_[r].bounds);
                if (dl < dr) {
                    if (dr <= best_t) push(r);
                    if (dl <= best_t) push(l);
                } else {
                    if (dl <= best_t) push(l);
                    if (dr <= best_t) push(r);
                }
            }
        }
        if (!hit) return false;
        out_t = best_t;
        out_normal = best_normal;
        return true;
    }

    math::AABB compute_aabb(const math::Transform& transform) const override {
        ensure_bvh();
        if (local_bounds_.is_empty()) return math::AABB::empty();
        const math::Transform world = transform * offset;
        const math::Vec3 c = world.transform_point(local_bounds_.center());
        const math::Vec3 h = local_bounds_.half_extents();
        const math::Mat3 r = world.rotation.to_mat3();
        const math::Vec3 ex{
            std::abs(r.m[0][0]) * h.x + std::abs(r.m[0][1]) * h.y + std::abs(r.m[0][2]) * h.z,
            std::abs(r.m[1][0]) * h.x + std::abs(r.m[1][1]) * h.y + std::abs(r.m[1][2]) * h.z,
            std::abs(r.m[2][0]) * h.x + std::abs(r.m[2][1]) * h.y + std::abs(r.m[2][2]) * h.z,
        };
        return {c - ex, c + ex};
    }

    math::Mat3 compute_inertia_tensor(float mass) const override {
        const math::AABB local = compute_aabb(math::Transform::identity());
        if (local.is_empty()) return math::Mat3::scale(mass * 0.1f);
        const math::Vec3 h = local.half_extents();
        return math::Mat3::diagonal(
            mass * (h.y * h.y + h.z * h.z) / 3.0f,
            mass * (h.x * h.x + h.z * h.z) / 3.0f,
            mass * (h.x * h.x + h.y * h.y) / 3.0f);
    }

private:
    void invalidate_bvh() { bvh_dirty_ = true; }

    struct BuildEntry {
        std::uint32_t index;
        math::AABB bounds;
        math::Vec3 centroid;
    };

    void ensure_bvh() const {
        if (!bvh_dirty_) return;
        bvh_dirty_ = false;
        bvh_nodes_.clear();
        bvh_tri_indices_.clear();
        local_bounds_ = math::AABB::empty();
        for (const auto& v : vertices_) local_bounds_.encapsulate(v);
        if (triangles_.empty() || vertices_.empty()) return;

        std::vector<BuildEntry> entries;
        entries.reserve(triangles_.size());
        for (std::uint32_t i = 0; i < static_cast<std::uint32_t>(triangles_.size()); ++i) {
            const Triangle& t = triangles_[i];
            if (t.a >= vertices_.size() || t.b >= vertices_.size() || t.c >= vertices_.size())
                continue;
            const math::Vec3& a = vertices_[t.a];
            const math::Vec3& b = vertices_[t.b];
            const math::Vec3& c = vertices_[t.c];
            if ((b - a).cross(c - a).length_squared() <= 1.0e-14f) continue;
            math::AABB box;
            box.encapsulate(a);
            box.encapsulate(b);
            box.encapsulate(c);
            entries.push_back({i, box, (a + b + c) * (1.0f / 3.0f)});
        }
        if (entries.empty()) return;

        bvh_tri_indices_.reserve(entries.size());
        bvh_nodes_.reserve(entries.size() * 2);
        build_bvh_node(entries, 0, static_cast<std::uint32_t>(entries.size()));
    }

    std::uint32_t build_bvh_node(std::vector<BuildEntry>& entries,
                                 std::uint32_t begin, std::uint32_t end) const {
        const std::uint32_t node_index = static_cast<std::uint32_t>(bvh_nodes_.size());
        bvh_nodes_.emplace_back();
        math::AABB bounds;
        math::AABB centroid_bounds;
        for (std::uint32_t i = begin; i < end; ++i) {
            bounds.encapsulate(entries[i].bounds);
            centroid_bounds.encapsulate(entries[i].centroid);
        }
        const std::uint32_t count = end - begin;
        constexpr std::uint32_t kLeafThreshold = 4;
        if (count <= kLeafThreshold) {
            BvhNode& node = bvh_nodes_[node_index];
            node.bounds = bounds;
            node.is_leaf = true;
            node.left_or_first = static_cast<std::uint32_t>(bvh_tri_indices_.size());
            node.right_or_count = count;
            for (std::uint32_t i = begin; i < end; ++i)
                bvh_tri_indices_.push_back(entries[i].index);
            return node_index;
        }
        const math::Vec3 extent = centroid_bounds.extents();
        int axis = 0;
        if (extent.y > extent.x) axis = 1;
        if (extent.z > extent[axis]) axis = 2;
        std::uint32_t mid = begin + count / 2;
        if (extent[axis] > 1.0e-6f) {
            const float split = centroid_bounds.center()[axis];
            auto it = std::partition(entries.begin() + begin, entries.begin() + end,
                                     [axis, split](const BuildEntry& e) {
                                         return e.centroid[axis] < split;
                                     });
            mid = static_cast<std::uint32_t>(it - entries.begin());
            if (mid == begin || mid == end) {
                mid = begin + count / 2;
                std::nth_element(entries.begin() + begin, entries.begin() + mid,
                                 entries.begin() + end,
                                 [axis](const BuildEntry& lhs, const BuildEntry& rhs) {
                                     return lhs.centroid[axis] < rhs.centroid[axis];
                                 });
            }
        }
        const std::uint32_t left = build_bvh_node(entries, begin, mid);
        const std::uint32_t right = build_bvh_node(entries, mid, end);
        BvhNode& node = bvh_nodes_[node_index];
        node.bounds = bounds;
        node.is_leaf = false;
        node.left_or_first = left;
        node.right_or_count = right;
        return node_index;
    }

    std::vector<math::Vec3> vertices_;
    std::vector<Triangle> triangles_;
    mutable std::vector<BvhNode> bvh_nodes_;
    mutable std::vector<std::uint32_t> bvh_tri_indices_;
    mutable math::AABB local_bounds_;
    mutable bool bvh_dirty_{true};
};

} // namespace butter
