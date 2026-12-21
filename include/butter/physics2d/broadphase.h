#pragma once

// Dynamic AABB tree for the 2D broad phase.
//
// Replaces the uniform grid that re-inserted every body (including static
// geometry) into cells on every step and sorted the resulting cell entries.
// A dynamic tree keeps one proxy per body and only re-inserts a proxy when its
// tight box leaves the fat box it was filed under, so resting and static bodies
// cost nothing per step. The same structure answers ray casts and AABB queries
// in O(log n) instead of scanning every body.
//
// The tree is a pure acceleration index: traversal uses fat boxes and callers
// always confirm a candidate with their own exact bounds, so results match a
// brute force scan exactly.

#include "butter/physics2d/shapes.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace butter::physics2d {

inline AABB merged(const AABB &a, const AABB &b) {
    return {{std::min(a.min.x, b.min.x), std::min(a.min.y, b.min.y)},
            {std::max(a.max.x, b.max.x), std::max(a.max.y, b.max.y)}};
}

inline bool contains(const AABB &outer, const AABB &inner) {
    return outer.min.x <= inner.min.x && outer.min.y <= inner.min.y &&
           outer.max.x >= inner.max.x && outer.max.y >= inner.max.y;
}

inline bool valid(const AABB &box) {
    return box.min.x <= box.max.x && box.min.y <= box.max.y;
}

inline AABB fatten(const AABB &box, float margin) {
    return {box.min - Vec2{margin, margin}, box.max + Vec2{margin, margin}};
}

inline float perimeter(const AABB &box) {
    return 2.0f * ((box.max.x - box.min.x) + (box.max.y - box.min.y));
}

class DynamicTree {
  public:
    static constexpr std::uint32_t null_node = 0;

    DynamicTree() { reset(); }
    void reset() {
        nodes_.assign(1, Node{});
        nodes_[0].height = -1;
        root_ = null_node;
        free_ = null_node;
        count_ = 0;
    }
    std::size_t size() const { return count_; }
    std::uint32_t root() const { return root_; }
    const AABB &fat_box(std::uint32_t id) const { return nodes_[id].box; }
    const AABB &tight_box(std::uint32_t id) const { return nodes_[id].tight; }
    std::uint32_t payload(std::uint32_t id) const { return nodes_[id].payload; }
    int height() const { return root_ == null_node ? 0 : nodes_[root_].height; }

    std::uint32_t create_proxy(const AABB &tight, std::uint32_t payload, float margin) {
        const std::uint32_t id = allocate();
        nodes_[id].tight = tight;
        nodes_[id].box = fatten(tight, margin);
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

    // Keep the margin used by pair filtering on every side. Predict motion
    // along each axis separately so a fast horizontal move does not expand
    // the candidate set vertically. Bound predictions by the proxy size to
    // avoid leaving a teleport-sized box in the tree.
    bool move_proxy(std::uint32_t id, const AABB &tight, Vec2 displacement, float margin) {
        Node &node = nodes_[id];
        node.tight = tight;
        const AABB padded = fatten(tight, margin);
        if (contains(node.box, padded))
            return false;
        remove_leaf(id);
        node.box = padded;
        // Stagger the prediction horizon across leaves so a group moving
        // at the same speed does not reinsert all its proxies in one frame.
        const float horizon = 16.0f + float((id >> 1) & 15u);
        for (int axis = 0; axis < 2; ++axis) {
            const float extent = (padded.max[axis] - padded.min[axis]) * .5f;
            const float ahead = std::clamp(horizon * displacement[axis], -extent, extent);
            const float past = std::clamp(-displacement[axis], -extent, extent);
            node.box.min[axis] += std::min(ahead, past);
            node.box.max[axis] += std::max(ahead, past);
        }
        insert_leaf(id);
        return true;
    }

    // Visit every leaf proxy whose fat box overlaps `box`. Used to maintain
    // a symmetric fat-box adjacency superset so moving bodies that remain
    // inside their fat box do not need to re-traverse the tree every step.
    template <class Visitor> void query_fat(const AABB &box, Visitor &&visit) const {
        if (root_ == null_node)
            return;
        auto &stack = query_stack_;
        stack.clear();
        stack.push_back(root_);
        while (!stack.empty()) {
            const std::uint32_t index = stack.back();
            stack.pop_back();
            if (!nodes_[index].box.overlaps(box))
                continue;
            if (nodes_[index].leaf()) {
                visit(nodes_[index].payload);
                continue;
            }
            stack.push_back(nodes_[index].child1);
            stack.push_back(nodes_[index].child2);
        }
    }

    // Visit every proxy whose bounds inflated by `margin` overlap `box`. This
    // is deliberately the same predicate callers apply themselves, so the tree
    // never hides a pair the caller would have accepted.
    template <class Visitor> void query(const AABB &box, float margin, Visitor &&visit) const {
        if (root_ == null_node)
            return;
        auto &stack = query_stack_;
        stack.clear();
        stack.push_back(root_);
        while (!stack.empty()) {
            const std::uint32_t index = stack.back();
            stack.pop_back();
            if (!nodes_[index].box.overlaps(box))
                continue;
            if (nodes_[index].leaf()) {
                if (fatten(nodes_[index].tight, margin).overlaps(box))
                    visit(nodes_[index].payload);
                continue;
            }
            stack.push_back(nodes_[index].child1);
            stack.push_back(nodes_[index].child2);
        }
    }

    // Like query(), but stops the traversal as soon as `visit` returns false.
    // Position correction only needs to know whether any obstacle is near, so
    // it does not have to enumerate the whole neighbourhood.
    template <class Visitor> void query_any(const AABB &box, float margin, Visitor &&visit) const {
        if (root_ == null_node)
            return;
        auto &stack = query_stack_;
        stack.clear();
        stack.push_back(root_);
        while (!stack.empty()) {
            const std::uint32_t index = stack.back();
            stack.pop_back();
            if (!nodes_[index].box.overlaps(box))
                continue;
            if (nodes_[index].leaf()) {
                if (fatten(nodes_[index].tight, margin).overlaps(box) &&
                    !visit(nodes_[index].payload))
                    return;
                continue;
            }
            stack.push_back(nodes_[index].child1);
            stack.push_back(nodes_[index].child2);
        }
    }

    // Visit the proxies whose fat box the ray crosses, nearest first, passing
    // the box entry distance. `visit` returns false to stop the traversal,
    // which lets a caller prune everything behind the closest exact hit.
    template <class Visitor>
    void raycast(Vec2 origin, Vec2 direction, float max_distance, Visitor &&visit) const {
        raycast_clipped(origin, direction, max_distance, [&](std::uint32_t payload, float entry) {
            return visit(payload, entry) ? max_distance : -1.0f;
        });
    }
    // Return a reduced maximum distance from the callback to prune internal
    // nodes too. A negative result terminates traversal; zero is a valid hit.
    template <class Visitor>
    void raycast_clipped(Vec2 origin, Vec2 direction, float max_distance, Visitor &&visit) const {
        if (root_ == null_node)
            return;
        const bool parallel_x = std::abs(direction.x) < 1.0e-8f;
        const bool parallel_y = std::abs(direction.y) < 1.0e-8f;
        const float inv_x = parallel_x ? 0.0f : 1.0f / direction.x;
        const float inv_y = parallel_y ? 0.0f : 1.0f / direction.y;
        raycast_clipped_precomputed(origin, inv_x, inv_y, parallel_x, parallel_y, max_distance,
                                    std::forward<Visitor>(visit));
    }

    template <class Visitor>
    void raycast_clipped_precomputed(Vec2 origin, float inv_x, float inv_y, bool parallel_x,
                                     bool parallel_y, float max_distance, Visitor &&visit) const {
        if (root_ == null_node)
            return;
        // A miss must be distinct from the public default (max float).
        auto entry_distance = [&](const AABB &box) {
            float lower = 0.0f, upper = max_distance;
            if (parallel_x) {
                if (origin.x < box.min.x || origin.x > box.max.x) return -1.0f;
            } else {
                const float min_x = (box.min.x - origin.x) * inv_x;
                const float max_x = (box.max.x - origin.x) * inv_x;
                lower = std::max(lower, std::min(min_x, max_x));
                upper = std::min(upper, std::max(min_x, max_x));
            }
            if (parallel_y) {
                if (origin.y < box.min.y || origin.y > box.max.y) return -1.0f;
            } else {
                const float min_y = (box.min.y - origin.y) * inv_y;
                const float max_y = (box.max.y - origin.y) * inv_y;
                lower = std::max(lower, std::min(min_y, max_y));
                upper = std::min(upper, std::max(min_y, max_y));
            }
            return lower <= upper ? lower : -1.0f;
        };
        RayStackEntry entry{root_, entry_distance(nodes_[root_].box)};
        if (entry.distance < 0.0f) return;

        // Descend directly to the near child. At most one deferred sibling
        // per level is needed. Local storage also permits nested ray filters.
        std::array<RayStackEntry, 64> local;
        std::vector<RayStackEntry> overflow;
        const auto depth = static_cast<std::size_t>(height());
        if (depth > local.size()) overflow.resize(depth);
        auto *stack = overflow.empty() ? local.data() : overflow.data();
        std::size_t pending = 0;
        for (;;) {
            const Node &node = nodes_[entry.node];
            if (node.leaf()) {
                const float limit = visit(node.payload, entry.distance);
                if (limit < 0.0f) return;
                max_distance = std::min(max_distance, limit);
            } else {
                const float d1 = entry_distance(nodes_[node.child1].box);
                const float d2 = entry_distance(nodes_[node.child2].box);
                if (d1 >= 0.0f && (d2 < 0.0f || d1 <= d2)) {
                    if (d2 >= 0.0f) stack[pending++] = {node.child2, d2};
                    entry = {node.child1, d1};
                    continue;
                }
                if (d2 >= 0.0f) {
                    if (d1 >= 0.0f) stack[pending++] = {node.child1, d1};
                    entry = {node.child2, d2};
                    continue;
                }
            }
            do {
                if (!pending) return;
                entry = stack[--pending];
            } while (entry.distance > max_distance);
        }
    }

    static float ray_box(Vec2 origin, Vec2 direction, const AABB &box) {
        float lower = 0, upper = std::numeric_limits<float>::max();
        for (int axis = 0; axis < 2; ++axis) {
            const float o = origin[axis], d = direction[axis];
            const float lo = box.min[axis], hi = box.max[axis];
            if (std::abs(d) < 1.0e-8f) {
                if (o < lo || o > hi)
                    return std::numeric_limits<float>::max();
                continue;
            }
            float t1 = (lo - o) / d, t2 = (hi - o) / d;
            if (t1 > t2)
                std::swap(t1, t2);
            lower = std::max(lower, t1);
            upper = std::min(upper, t2);
            if (lower > upper)
                return std::numeric_limits<float>::max();
        }
        return std::max(0.0f, lower);
    }

    // Structural sanity used by tests and diagnostics.
    bool validate() const {
        if (root_ == null_node)
            return true;
        if (nodes_[root_].parent != null_node)
            return false;
        return validate_node(root_);
    }
    std::size_t node_count() const { return nodes_.size(); }

  private:
    struct Node {
        AABB box{}, tight{};
        std::uint32_t parent{null_node}, child1{null_node}, child2{null_node};
        std::uint32_t payload{null_node};
        int height{-1};
        bool leaf() const { return child1 == null_node; }
    };

    bool validate_node(std::uint32_t index) const {
        if (nodes_[index].leaf())
            return nodes_[index].height == 0;
        const std::uint32_t child1 = nodes_[index].child1, child2 = nodes_[index].child2;
        if (nodes_[child1].parent != index || nodes_[child2].parent != index)
            return false;
        if (nodes_[index].height != 1 + std::max(nodes_[child1].height, nodes_[child2].height))
            return false;
        if (!contains(nodes_[index].box, nodes_[child1].box) ||
            !contains(nodes_[index].box, nodes_[child2].box))
            return false;
        return validate_node(child1) && validate_node(child2);
    }

    std::uint32_t allocate() {
        if (free_ == null_node) {
            nodes_.emplace_back();
            return std::uint32_t(nodes_.size() - 1);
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
        const AABB leaf_box = nodes_[leaf].box;
        // Walk down towards the cheapest sibling using the surface-area
        // heuristic, exactly like Box2D's b2DynamicTree::InsertLeaf.
        std::uint32_t index = root_;
        while (!nodes_[index].leaf()) {
            const std::uint32_t child1 = nodes_[index].child1, child2 = nodes_[index].child2;
            const float area = perimeter(nodes_[index].box);
            const float combined = perimeter(merged(nodes_[index].box, leaf_box));
            const float inheritance = 2.0f * (combined - area);
            const float cost = 2.0f * combined;
            const float cost1 = 2.0f * (perimeter(merged(nodes_[child1].box, leaf_box)) -
                                        perimeter(nodes_[child1].box)) +
                                inheritance;
            const float cost2 = 2.0f * (perimeter(merged(nodes_[child2].box, leaf_box)) -
                                        perimeter(nodes_[child2].box)) +
                                inheritance;
            if (cost < cost1 && cost < cost2)
                break;
            index = cost1 < cost2 ? child1 : child2;
        }
        const std::uint32_t sibling = index;
        const std::uint32_t old_parent = nodes_[sibling].parent;
        const std::uint32_t new_parent = allocate();
        nodes_[new_parent].parent = old_parent;
        nodes_[new_parent].box = merged(leaf_box, nodes_[sibling].box);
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
        } else
            root_ = new_parent;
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
            const std::uint32_t child1 = nodes_[index].child1, child2 = nodes_[index].child2;
            nodes_[index].box = merged(nodes_[child1].box, nodes_[child2].box);
            nodes_[index].height = 1 + std::max(nodes_[child1].height, nodes_[child2].height);
            index = nodes_[index].parent;
        }
    }

    // Rotate a subtree when one side is more than one level deeper.
    std::uint32_t balance(std::uint32_t a) {
        if (nodes_[a].leaf() || nodes_[a].height < 2)
            return a;
        const std::uint32_t b = nodes_[a].child1, c = nodes_[a].child2;
        const int difference = nodes_[c].height - nodes_[b].height;
        if (difference > 1) {
            const std::uint32_t f = nodes_[c].child1, g = nodes_[c].child2;
            const std::uint32_t parent = nodes_[a].parent;
            nodes_[c].child1 = a;
            nodes_[c].parent = parent;
            nodes_[a].parent = c;
            if (parent != null_node) {
                if (nodes_[parent].child1 == a)
                    nodes_[parent].child1 = c;
                else
                    nodes_[parent].child2 = c;
            } else
                root_ = c;
            if (nodes_[f].height > nodes_[g].height) {
                nodes_[c].child2 = f;
                nodes_[a].child2 = g;
                nodes_[g].parent = a;
                nodes_[a].box = merged(nodes_[b].box, nodes_[g].box);
                nodes_[c].box = merged(nodes_[a].box, nodes_[f].box);
                nodes_[a].height = 1 + std::max(nodes_[b].height, nodes_[g].height);
                nodes_[c].height = 1 + std::max(nodes_[a].height, nodes_[f].height);
            } else {
                nodes_[c].child2 = g;
                nodes_[a].child2 = f;
                nodes_[f].parent = a;
                nodes_[a].box = merged(nodes_[b].box, nodes_[f].box);
                nodes_[c].box = merged(nodes_[a].box, nodes_[g].box);
                nodes_[a].height = 1 + std::max(nodes_[b].height, nodes_[f].height);
                nodes_[c].height = 1 + std::max(nodes_[a].height, nodes_[g].height);
            }
            return c;
        }
        if (difference < -1) {
            const std::uint32_t f = nodes_[b].child1, g = nodes_[b].child2;
            const std::uint32_t parent = nodes_[a].parent;
            nodes_[b].child1 = a;
            nodes_[b].parent = parent;
            nodes_[a].parent = b;
            if (parent != null_node) {
                if (nodes_[parent].child1 == a)
                    nodes_[parent].child1 = b;
                else
                    nodes_[parent].child2 = b;
            } else
                root_ = b;
            if (nodes_[f].height > nodes_[g].height) {
                nodes_[b].child2 = f;
                nodes_[a].child1 = g;
                nodes_[g].parent = a;
                nodes_[a].box = merged(nodes_[c].box, nodes_[g].box);
                nodes_[b].box = merged(nodes_[a].box, nodes_[f].box);
                nodes_[a].height = 1 + std::max(nodes_[c].height, nodes_[g].height);
                nodes_[b].height = 1 + std::max(nodes_[a].height, nodes_[f].height);
            } else {
                nodes_[b].child2 = g;
                nodes_[a].child1 = f;
                nodes_[f].parent = a;
                nodes_[a].box = merged(nodes_[c].box, nodes_[f].box);
                nodes_[b].box = merged(nodes_[a].box, nodes_[g].box);
                nodes_[a].height = 1 + std::max(nodes_[c].height, nodes_[f].height);
                nodes_[b].height = 1 + std::max(nodes_[a].height, nodes_[g].height);
            }
            return b;
        }
        return a;
    }

    struct RayStackEntry {
        std::uint32_t node;
        float distance;
    };
    std::vector<Node> nodes_;
    std::uint32_t root_{null_node}, free_{null_node};
    std::size_t count_{};
    // Query scratch. Kept on the tree so repeated queries do not allocate.
    mutable std::vector<std::uint32_t> query_stack_;
};

// Compact, SAH-built static BVH for 2D static environments and fast ray/AABB queries.
// Nodes are 32 bytes (two per cache line) with tight bounds and pre-order layout.
class StaticBvh2D {
  public:
    struct Leaf {
        AABB box{};
        Vec2 center{};
        std::uint32_t body{0};
        std::uint32_t fixture{0xffffffffu};
    };
    struct alignas(32) Node {
        AABB box{};
        std::uint32_t first{0};
        std::uint32_t second{0};
        std::uint32_t count{0};
        std::uint32_t pad{0};
    };

    void clear() {
        nodes_.clear();
        leaves_.clear();
    }
    bool empty() const { return nodes_.empty(); }
    std::size_t leaf_count() const { return leaves_.size(); }
    std::size_t node_count() const { return nodes_.size(); }

    void build(std::vector<Leaf> leaves) {
        nodes_.clear();
        leaves_ = std::move(leaves);
        if (leaves_.empty())
            return;
        nodes_.reserve(leaves_.size() * 2);
        build_recursive(0, static_cast<std::uint32_t>(leaves_.size()));
    }

    template <class Visitor>
    void query(const AABB &area, Visitor &&visit) const {
        if (nodes_.empty())
            return;
        std::uint32_t stack[64];
        std::vector<std::uint32_t> spill;
        std::size_t top = 0;
        stack[top++] = 0;
        while (top > 0 || !spill.empty()) {
            const std::uint32_t idx = !spill.empty() ? spill.back() : stack[--top];
            if (!spill.empty())
                spill.pop_back();
            const Node &n = nodes_[idx];
            if (!n.box.overlaps(area))
                continue;
            if (n.count > 0) {
                for (std::uint32_t k = 0; k < n.count; ++k) {
                    const Leaf &leaf = leaves_[n.first + k];
                    if (leaf.box.overlaps(area))
                        visit(leaf.body, leaf.fixture);
                }
                continue;
            }
            if (top + 2 <= 64) {
                stack[top++] = n.second;
                stack[top++] = n.first;
            } else {
                spill.push_back(n.second);
                spill.push_back(n.first);
            }
        }
    }

    template <class Visitor>
    void raycast_clipped(Vec2 origin, float inv_x, float inv_y, bool parallel_x, bool parallel_y,
                         float max_distance, Visitor &&visit) const {
        if (nodes_.empty())
            return;
        auto entry_distance = [&](const AABB &box) -> float {
            float lower = 0.0f, upper = max_distance;
            if (parallel_x) {
                if (origin.x < box.min.x || origin.x > box.max.x) return -1.0f;
            } else {
                const float t1 = (box.min.x - origin.x) * inv_x;
                const float t2 = (box.max.x - origin.x) * inv_x;
                lower = std::max(lower, std::min(t1, t2));
                upper = std::min(upper, std::max(t1, t2));
            }
            if (parallel_y) {
                if (origin.y < box.min.y || origin.y > box.max.y) return -1.0f;
            } else {
                const float t1 = (box.min.y - origin.y) * inv_y;
                const float t2 = (box.max.y - origin.y) * inv_y;
                lower = std::max(lower, std::min(t1, t2));
                upper = std::min(upper, std::max(t1, t2));
            }
            return lower <= upper ? lower : -1.0f;
        };
        const float root_d = entry_distance(nodes_[0].box);
        if (root_d < 0.0f)
            return;
        struct Entry {
            std::uint32_t node;
            float dist;
        };
        Entry stack[64];
        std::vector<Entry> spill;
        std::size_t pending = 0;
        Entry cur{0, root_d};
        for (;;) {
            const Node &n = nodes_[cur.node];
            if (n.count > 0) {
                for (std::uint32_t k = 0; k < n.count; ++k) {
                    const Leaf &leaf = leaves_[n.first + k];
                    const float ld = entry_distance(leaf.box);
                    if (ld < 0.0f || ld > max_distance)
                        continue;
                    const float limit = visit(leaf.body, leaf.fixture, ld);
                    if (limit < 0.0f)
                        return;
                    max_distance = std::min(max_distance, limit);
                }
            } else {
                const float d1 = entry_distance(nodes_[n.first].box);
                const float d2 = entry_distance(nodes_[n.second].box);
                if (d1 >= 0.0f && (d2 < 0.0f || d1 <= d2)) {
                    if (d2 >= 0.0f) {
                        if (pending < 64) stack[pending++] = {n.second, d2};
                        else spill.push_back({n.second, d2});
                    }
                    cur = {n.first, d1};
                    continue;
                }
                if (d2 >= 0.0f) {
                    if (d1 >= 0.0f) {
                        if (pending < 64) stack[pending++] = {n.first, d1};
                        else spill.push_back({n.first, d1});
                    }
                    cur = {n.second, d2};
                    continue;
                }
            }
            for (;;) {
                if (!spill.empty()) {
                    cur = spill.back();
                    spill.pop_back();
                } else if (pending > 0) {
                    cur = stack[--pending];
                } else {
                    return;
                }
                if (cur.dist <= max_distance)
                    break;
            }
        }
    }

  private:
    static constexpr std::uint32_t kLeafMax = 2;

    std::uint32_t build_recursive(std::uint32_t begin, std::uint32_t end) {
        const std::uint32_t node_idx = static_cast<std::uint32_t>(nodes_.size());
        nodes_.emplace_back();
        AABB bounds = leaves_[begin].box;
        AABB centroid_bounds{leaves_[begin].center, leaves_[begin].center};
        for (std::uint32_t i = begin + 1; i < end; ++i) {
            bounds = merged(bounds, leaves_[i].box);
            centroid_bounds.min.x = std::min(centroid_bounds.min.x, leaves_[i].center.x);
            centroid_bounds.min.y = std::min(centroid_bounds.min.y, leaves_[i].center.y);
            centroid_bounds.max.x = std::max(centroid_bounds.max.x, leaves_[i].center.x);
            centroid_bounds.max.y = std::max(centroid_bounds.max.y, leaves_[i].center.y);
        }
        nodes_[node_idx].box = bounds;
        const std::uint32_t count = end - begin;
        if (count <= kLeafMax) {
            nodes_[node_idx].first = begin;
            nodes_[node_idx].count = count;
            return node_idx;
        }
        const Vec2 extent = centroid_bounds.max - centroid_bounds.min;
        const int axis = extent.y > extent.x ? 1 : 0;
        std::uint32_t mid = begin + count / 2;
        if (extent[axis] > 1.0e-6f) {
            constexpr int kBins = 8;
            struct Bin {
                AABB box{{std::numeric_limits<float>::max(), std::numeric_limits<float>::max()},
                         {-std::numeric_limits<float>::max(), -std::numeric_limits<float>::max()}};
                std::uint32_t count{0};
            };
            Bin bins[kBins]{};
            const float inv_ext = static_cast<float>(kBins) / extent[axis];
            const float base = centroid_bounds.min[axis];
            for (std::uint32_t i = begin; i < end; ++i) {
                int b = static_cast<int>((leaves_[i].center[axis] - base) * inv_ext);
                b = std::clamp(b, 0, kBins - 1);
                bins[b].box = bins[b].count ? merged(bins[b].box, leaves_[i].box) : leaves_[i].box;
                ++bins[b].count;
            }
            float left_perim[kBins - 1]{};
            std::uint32_t left_count[kBins - 1]{};
            AABB acc{};
            std::uint32_t acc_count = 0;
            for (int i = 0; i < kBins - 1; ++i) {
                if (bins[i].count) {
                    acc = acc_count ? merged(acc, bins[i].box) : bins[i].box;
                    acc_count += bins[i].count;
                }
                left_perim[i] = acc_count ? perimeter(acc) : 0.0f;
                left_count[i] = acc_count;
            }
            float best_cost = std::numeric_limits<float>::max();
            int best_split = -1;
            acc_count = 0;
            for (int i = kBins - 1; i >= 1; --i) {
                if (bins[i].count) {
                    acc = acc_count ? merged(acc, bins[i].box) : bins[i].box;
                    acc_count += bins[i].count;
                }
                if (left_count[i - 1] > 0 && acc_count > 0) {
                    const float cost = left_perim[i - 1] * float(left_count[i - 1]) +
                                       perimeter(acc) * float(acc_count);
                    if (cost < best_cost) {
                        best_cost = cost;
                        best_split = i;
                    }
                }
            }
            if (best_split > 0) {
                const float split_pos = base + extent[axis] * (float(best_split) / float(kBins));
                auto it = std::partition(leaves_.begin() + begin, leaves_.begin() + end,
                                         [&](const Leaf &l) { return l.center[axis] < split_pos; });
                mid = static_cast<std::uint32_t>(it - leaves_.begin());
            }
            if (mid == begin || mid == end) {
                mid = begin + count / 2;
                std::nth_element(leaves_.begin() + begin, leaves_.begin() + mid, leaves_.begin() + end,
                                 [axis](const Leaf &a, const Leaf &b) { return a.center[axis] < b.center[axis]; });
            }
        }
        const std::uint32_t left = build_recursive(begin, mid);
        const std::uint32_t right = build_recursive(mid, end);
        nodes_[node_idx].first = left;
        nodes_[node_idx].second = right;
        nodes_[node_idx].count = 0;
        return node_idx;
    }

    std::vector<Node> nodes_;
    std::vector<Leaf> leaves_;
};

} // namespace butter::physics2d
