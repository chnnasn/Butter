#pragma once

// Dynamic 3D AABB tree for Butter's 3D broad phase.
//
// Maintains one proxy per finite-bounds body using a surface-area heuristic
// (SAH) binary tree with AVL-style height balancing. Resting and static bodies
// remain untouched until their tight AABB leaves their fat box, avoiding
// per-step spatial-hash rebuilds while accelerating AABB queries and raycasts
// to O(log N).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "butter/math/aabb.h"
#include "butter/math/vec3.h"

namespace butter::detail {

inline bool aabb_is_finite(const math::AABB& box) {
    return !box.is_empty() &&
           std::isfinite(box.min.x) && std::isfinite(box.min.y) && std::isfinite(box.min.z) &&
           std::isfinite(box.max.x) && std::isfinite(box.max.y) && std::isfinite(box.max.z);
}

inline bool aabb_contains(const math::AABB& outer, const math::AABB& inner) {
    return outer.min.x <= inner.min.x && outer.min.y <= inner.min.y && outer.min.z <= inner.min.z &&
           outer.max.x >= inner.max.x && outer.max.y >= inner.max.y && outer.max.z >= inner.max.z;
}

inline math::AABB aabb_merge(const math::AABB& a, const math::AABB& b) {
    return {a.min.component_min(b.min), a.max.component_max(b.max)};
}

inline float aabb_surface_area(const math::AABB& box) {
    const math::Vec3 d = box.max - box.min;
    return 2.0f * (d.x * d.y + d.y * d.z + d.z * d.x);
}

inline float ray_aabb_entry(const math::Vec3& origin, const math::Vec3& direction,
                            const math::AABB& box) {
    float lower = 0.0f;
    float upper = std::numeric_limits<float>::max();
    for (int axis = 0; axis < 3; ++axis) {
        const float o = origin[axis];
        const float d = direction[axis];
        const float lo = box.min[axis];
        const float hi = box.max[axis];
        if (std::abs(d) < 1.0e-8f) {
            if (o < lo || o > hi) return std::numeric_limits<float>::max();
            continue;
        }
        float t1 = (lo - o) / d;
        float t2 = (hi - o) / d;
        if (t1 > t2) std::swap(t1, t2);
        lower = std::max(lower, t1);
        upper = std::min(upper, t2);
        if (lower > upper) return std::numeric_limits<float>::max();
    }
    return std::max(0.0f, lower);
}

class DynamicTree3D {
public:
    static constexpr std::uint32_t null_node = 0;

    DynamicTree3D() { reset(); }

    void reset() {
        nodes_.assign(1, Node{});
        nodes_[0].height = -1;
        root_ = null_node;
        free_ = null_node;
        count_ = 0;
    }

    std::size_t size() const { return count_; }
    std::uint32_t root() const { return root_; }
    const math::AABB& fat_box(std::uint32_t id) const { return nodes_[id].box; }
    const math::AABB& tight_box(std::uint32_t id) const { return nodes_[id].tight; }
    std::uint32_t payload(std::uint32_t id) const { return nodes_[id].payload; }
    int height() const { return root_ == null_node ? 0 : nodes_[root_].height; }

    std::uint32_t create_proxy(const math::AABB& tight, std::uint32_t payload, float margin) {
        const std::uint32_t id = allocate();
        nodes_[id].tight = tight;
        nodes_[id].box = tight.expanded(margin);
        nodes_[id].payload = payload;
        nodes_[id].height = 0;
        insert_leaf(id);
        ++count_;
        return id;
    }

    void destroy_proxy(std::uint32_t id) {
        remove_leaf(id);
        free_node(id);
        --count_;
    }

    bool move_proxy(std::uint32_t id, const math::AABB& tight,
                    const math::Vec3& displacement, float margin) {
        Node& node = nodes_[id];
        node.tight = tight;
        if (aabb_contains(node.box, tight.expanded(margin))) {
            return false;
        }
        remove_leaf(id);
        const float disp = std::max({std::abs(displacement.x),
                                     std::abs(displacement.y),
                                     std::abs(displacement.z)});
        node.box = tight.expanded(margin + disp);
        insert_leaf(id);
        return true;
    }

    template <class Visitor>
    void query_fat(const math::AABB& box, Visitor&& visit) const {
        if (root_ == null_node) return;
        query_stack_.clear();
        query_stack_.push_back(root_);
        while (!query_stack_.empty()) {
            const std::uint32_t index = query_stack_.back();
            query_stack_.pop_back();
            if (!nodes_[index].box.overlaps(box)) continue;
            if (nodes_[index].leaf()) {
                visit(nodes_[index].payload);
                continue;
            }
            query_stack_.push_back(nodes_[index].child1);
            query_stack_.push_back(nodes_[index].child2);
        }
    }

    template <class Visitor>
    void query(const math::AABB& box, float margin, Visitor&& visit) const {
        if (root_ == null_node) return;
        query_stack_.clear();
        query_stack_.push_back(root_);
        while (!query_stack_.empty()) {
            const std::uint32_t index = query_stack_.back();
            query_stack_.pop_back();
            if (!nodes_[index].box.overlaps(box)) continue;
            if (nodes_[index].leaf()) {
                if (nodes_[index].tight.expanded(margin).overlaps(box)) {
                    visit(nodes_[index].payload);
                }
                continue;
            }
            query_stack_.push_back(nodes_[index].child1);
            query_stack_.push_back(nodes_[index].child2);
        }
    }

    template <class Visitor>
    void raycast_clipped(const math::Vec3& origin, const math::Vec3& direction,
                         float max_distance, Visitor&& visit) const {
        if (root_ == null_node) return;
        ray_stack_.clear();
        ray_stack_.push_back(root_);
        while (!ray_stack_.empty()) {
            const std::uint32_t index = ray_stack_.back();
            ray_stack_.pop_back();
            const float dist = ray_aabb_entry(origin, direction, nodes_[index].box);
            if (dist > max_distance) continue;
            if (nodes_[index].leaf()) {
                const float limit = visit(nodes_[index].payload, dist);
                if (limit < 0.0f) return;
                max_distance = std::min(max_distance, limit);
                continue;
            }
            const std::uint32_t c1 = nodes_[index].child1;
            const std::uint32_t c2 = nodes_[index].child2;
            const float d1 = ray_aabb_entry(origin, direction, nodes_[c1].box);
            const float d2 = ray_aabb_entry(origin, direction, nodes_[c2].box);
            if (d1 > d2) {
                if (d1 <= max_distance) ray_stack_.push_back(c1);
                if (d2 <= max_distance) ray_stack_.push_back(c2);
            } else {
                if (d2 <= max_distance) ray_stack_.push_back(c2);
                if (d1 <= max_distance) ray_stack_.push_back(c1);
            }
        }
    }

    bool validate() const {
        if (root_ == null_node) return true;
        if (nodes_[root_].parent != null_node) return false;
        return validate_node(root_);
    }

private:
    struct Node {
        math::AABB box{};
        math::AABB tight{};
        std::uint32_t parent{null_node};
        std::uint32_t child1{null_node};
        std::uint32_t child2{null_node};
        std::uint32_t payload{null_node};
        int height{-1};
        bool leaf() const { return child1 == null_node; }
    };

    bool validate_node(std::uint32_t index) const {
        if (nodes_[index].leaf()) return nodes_[index].height == 0;
        const std::uint32_t c1 = nodes_[index].child1;
        const std::uint32_t c2 = nodes_[index].child2;
        if (nodes_[c1].parent != index || nodes_[c2].parent != index) return false;
        if (nodes_[index].height != 1 + std::max(nodes_[c1].height, nodes_[c2].height)) return false;
        if (!aabb_contains(nodes_[index].box, nodes_[c1].box) ||
            !aabb_contains(nodes_[index].box, nodes_[c2].box)) return false;
        return validate_node(c1) && validate_node(c2);
    }

    std::uint32_t allocate() {
        if (free_ == null_node) {
            nodes_.emplace_back();
            return static_cast<std::uint32_t>(nodes_.size() - 1);
        }
        const std::uint32_t id = free_;
        free_ = nodes_[id].parent;
        nodes_[id] = Node{};
        return id;
    }

    void free_node(std::uint32_t id) {
        nodes_[id] = Node{};
        nodes_[id].height = -1;
        nodes_[id].parent = free_;
        free_ = id;
    }

    void insert_leaf(std::uint32_t leaf) {
        if (root_ == null_node) {
            root_ = leaf;
            nodes_[leaf].parent = null_node;
            return;
        }
        const math::AABB leaf_box = nodes_[leaf].box;
        std::uint32_t index = root_;
        while (!nodes_[index].leaf()) {
            const std::uint32_t c1 = nodes_[index].child1;
            const std::uint32_t c2 = nodes_[index].child2;
            const float area = aabb_surface_area(nodes_[index].box);
            const float combined = aabb_surface_area(aabb_merge(nodes_[index].box, leaf_box));
            const float cost = 2.0f * combined;
            const float inheritance = 2.0f * (combined - area);
            const float cost1 = 2.0f * (aabb_surface_area(aabb_merge(nodes_[c1].box, leaf_box)) -
                                        aabb_surface_area(nodes_[c1].box)) + inheritance;
            const float cost2 = 2.0f * (aabb_surface_area(aabb_merge(nodes_[c2].box, leaf_box)) -
                                        aabb_surface_area(nodes_[c2].box)) + inheritance;
            if (cost < cost1 && cost < cost2) break;
            index = cost1 < cost2 ? c1 : c2;
        }
        const std::uint32_t sibling = index;
        const std::uint32_t old_parent = nodes_[sibling].parent;
        const std::uint32_t new_parent = allocate();
        nodes_[new_parent].parent = old_parent;
        nodes_[new_parent].box = aabb_merge(leaf_box, nodes_[sibling].box);
        nodes_[new_parent].height = nodes_[sibling].height + 1;
        nodes_[new_parent].payload = null_node;
        nodes_[new_parent].child1 = sibling;
        nodes_[new_parent].child2 = leaf;
        nodes_[sibling].parent = new_parent;
        nodes_[leaf].parent = new_parent;
        if (old_parent != null_node) {
            if (nodes_[old_parent].child1 == sibling)
                nodes_[old_parent].child1 = new_parent;
            else
                nodes_[old_parent].child2 = new_parent;
        } else {
            root_ = new_parent;
        }
        refit_upward(nodes_[leaf].parent);
    }

    void remove_leaf(std::uint32_t leaf) {
        if (leaf == root_) {
            root_ = null_node;
            return;
        }
        const std::uint32_t parent = nodes_[leaf].parent;
        const std::uint32_t grand = nodes_[parent].parent;
        const std::uint32_t sibling =
            nodes_[parent].child1 == leaf ? nodes_[parent].child2 : nodes_[parent].child1;
        if (grand != null_node) {
            if (nodes_[grand].child1 == parent)
                nodes_[grand].child1 = sibling;
            else
                nodes_[grand].child2 = sibling;
            nodes_[sibling].parent = grand;
            free_node(parent);
            refit_upward(grand);
        } else {
            root_ = sibling;
            nodes_[sibling].parent = null_node;
            free_node(parent);
        }
        nodes_[leaf].parent = null_node;
    }

    void refit_upward(std::uint32_t index) {
        while (index != null_node) {
            index = balance(index);
            const std::uint32_t c1 = nodes_[index].child1;
            const std::uint32_t c2 = nodes_[index].child2;
            nodes_[index].box = aabb_merge(nodes_[c1].box, nodes_[c2].box);
            nodes_[index].height = 1 + std::max(nodes_[c1].height, nodes_[c2].height);
            index = nodes_[index].parent;
        }
    }

    std::uint32_t balance(std::uint32_t a) {
        if (nodes_[a].leaf() || nodes_[a].height < 2) return a;
        const std::uint32_t b = nodes_[a].child1;
        const std::uint32_t c = nodes_[a].child2;
        const int diff = nodes_[c].height - nodes_[b].height;
        if (diff > 1) {
            const std::uint32_t f = nodes_[c].child1;
            const std::uint32_t g = nodes_[c].child2;
            const std::uint32_t parent = nodes_[a].parent;
            nodes_[c].child1 = a;
            nodes_[c].parent = parent;
            nodes_[a].parent = c;
            if (parent != null_node) {
                if (nodes_[parent].child1 == a) nodes_[parent].child1 = c;
                else nodes_[parent].child2 = c;
            } else {
                root_ = c;
            }
            if (nodes_[f].height > nodes_[g].height) {
                nodes_[c].child2 = f;
                nodes_[a].child2 = g;
                nodes_[g].parent = a;
                nodes_[a].box = aabb_merge(nodes_[b].box, nodes_[g].box);
                nodes_[c].box = aabb_merge(nodes_[a].box, nodes_[f].box);
                nodes_[a].height = 1 + std::max(nodes_[b].height, nodes_[g].height);
                nodes_[c].height = 1 + std::max(nodes_[a].height, nodes_[f].height);
            } else {
                nodes_[c].child2 = g;
                nodes_[a].child2 = f;
                nodes_[f].parent = a;
                nodes_[a].box = aabb_merge(nodes_[b].box, nodes_[f].box);
                nodes_[c].box = aabb_merge(nodes_[a].box, nodes_[g].box);
                nodes_[a].height = 1 + std::max(nodes_[b].height, nodes_[f].height);
                nodes_[c].height = 1 + std::max(nodes_[a].height, nodes_[g].height);
            }
            return c;
        }
        if (diff < -1) {
            const std::uint32_t f = nodes_[b].child1;
            const std::uint32_t g = nodes_[b].child2;
            const std::uint32_t parent = nodes_[a].parent;
            nodes_[b].child1 = a;
            nodes_[b].parent = parent;
            nodes_[a].parent = b;
            if (parent != null_node) {
                if (nodes_[parent].child1 == a) nodes_[parent].child1 = b;
                else nodes_[parent].child2 = b;
            } else {
                root_ = b;
            }
            if (nodes_[f].height > nodes_[g].height) {
                nodes_[b].child2 = f;
                nodes_[a].child1 = g;
                nodes_[g].parent = a;
                nodes_[a].box = aabb_merge(nodes_[c].box, nodes_[g].box);
                nodes_[b].box = aabb_merge(nodes_[a].box, nodes_[f].box);
                nodes_[a].height = 1 + std::max(nodes_[c].height, nodes_[g].height);
                nodes_[b].height = 1 + std::max(nodes_[a].height, nodes_[f].height);
            } else {
                nodes_[b].child2 = g;
                nodes_[a].child1 = f;
                nodes_[f].parent = a;
                nodes_[a].box = aabb_merge(nodes_[c].box, nodes_[f].box);
                nodes_[b].box = aabb_merge(nodes_[a].box, nodes_[g].box);
                nodes_[a].height = 1 + std::max(nodes_[c].height, nodes_[f].height);
                nodes_[b].height = 1 + std::max(nodes_[a].height, nodes_[g].height);
            }
            return b;
        }
        return a;
    }

    std::vector<Node> nodes_;
    std::uint32_t root_{null_node};
    std::uint32_t free_{null_node};
    std::size_t count_{0};
    mutable std::vector<std::uint32_t> query_stack_;
    mutable std::vector<std::uint32_t> ray_stack_;
};

} // namespace butter::detail
