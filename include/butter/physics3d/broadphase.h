#pragma once

#include "butter/math/aabb.h"
#include "butter/math/vec3.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <optional>
#include <vector>

namespace butter::physics3d {

using math::AABB;
using math::Vec3;

inline AABB merged(const AABB &a, const AABB &b) {
    return {a.min.component_min(b.min), a.max.component_max(b.max)};
}

inline bool contains(const AABB &outer, const AABB &inner) {
    return outer.min.x <= inner.min.x && outer.min.y <= inner.min.y && outer.min.z <= inner.min.z &&
           outer.max.x >= inner.max.x && outer.max.y >= inner.max.y && outer.max.z >= inner.max.z;
}

inline bool valid(const AABB &box) {
    return std::isfinite(box.min.x) && std::isfinite(box.min.y) && std::isfinite(box.min.z) &&
           std::isfinite(box.max.x) && std::isfinite(box.max.y) && std::isfinite(box.max.z) &&
           box.min.x <= box.max.x && box.min.y <= box.max.y && box.min.z <= box.max.z;
}

inline AABB fatten(const AABB &box, float margin) {
    const Vec3 m{margin, margin, margin};
    return {box.min - m, box.max + m};
}

inline float surface_area(const AABB &box) {
    const Vec3 d = box.max - box.min;
    return 2.0f * (d.x * d.y + d.y * d.z + d.z * d.x);
}

// 3D SAH Dynamic AABB Tree matching physics2d::DynamicTree semantics.
class DynamicTree {
  public:
    static constexpr std::uint32_t kNull = 0xffffffffu;

    void clear() {
        nodes_.clear();
        root_ = kNull;
        free_list_ = kNull;
        proxy_count_ = 0;
    }

    std::size_t size() const { return proxy_count_; }

    std::uint32_t create_proxy(const AABB &bounds, std::uint32_t payload, float margin) {
        const std::uint32_t id = allocate_node();
        nodes_[id].bounds = fatten(bounds, margin);
        nodes_[id].payload = payload;
        nodes_[id].height = 0;
        nodes_[id].leaf = true;
        insert_leaf(id);
        ++proxy_count_;
        return id;
    }

    void destroy_proxy(std::uint32_t id) {
        if (id >= nodes_.size() || !nodes_[id].leaf)
            return;
        remove_leaf(id);
        free_node(id);
        if (proxy_count_ > 0)
            --proxy_count_;
    }

    bool move_proxy(std::uint32_t id, const AABB &bounds, Vec3 displacement, float margin) {
        if (id >= nodes_.size() || !nodes_[id].leaf)
            return false;
        const auto &old = nodes_[id].bounds;
        const bool inside = contains(old, bounds);
        AABB swept = fatten(bounds, margin);
        // The swept box only grows below. Most leaves already fit the
        // shrink tolerance without computing a predicted sweep.
        if (inside && contains(fatten(swept, margin * 4), old))
            return false;
        // Keep the previous segment for reversals. A bounded lookahead
        // amortizes reinsertion for steady movers without growing the box
        // perpendicular to their motion. Retire oversized boxes after stops.
        // Stagger the prediction horizon across leaves so a group moving
        // at the same speed does not reinsert all its proxies in one frame.
        const float horizon = 12.0f + float((id >> 1) & 7u);
        for (int axis = 0; axis < 3; ++axis) {
            const float width = bounds.max[axis] - bounds.min[axis] + 2 * margin;
            const float past = std::clamp(-displacement[axis], -4 * width, 4 * width);
            // Keep fast reversals within the shrink tolerance.
            const float extent = std::min(.5f * width, 4 * margin);
            const float ahead = std::abs(displacement[axis]) > .25f * margin
                                    ? std::copysign(margin, displacement[axis])
                                    : std::clamp(horizon * displacement[axis], -extent, extent);
            swept.min[axis] += std::min({0.0f, past, ahead});
            swept.max[axis] += std::max({0.0f, past, ahead});
        }
        if (inside && contains(fatten(swept, margin * 4), old))
            return false;
        remove_leaf(id);
        nodes_[id].bounds = swept;
        insert_leaf(id);
        return true;
    }

    void set_payload(std::uint32_t id, std::uint32_t payload) {
        if (id < nodes_.size())
            nodes_[id].payload = payload;
    }

    std::uint32_t payload(std::uint32_t id) const {
        return id < nodes_.size() ? nodes_[id].payload : kNull;
    }

    const AABB &fat_bounds(std::uint32_t id) const { return nodes_[id].bounds; }

    template <class Callback>
    void query(const AABB &area, Callback &&callback) const {
        if (root_ == kNull)
            return;
        std::uint32_t stack[256];
        std::optional<std::vector<std::uint32_t>> overflow;
        std::size_t top = 0;
        stack[top++] = root_;
        while (top > 0 || (overflow && !overflow->empty())) {
            std::uint32_t id;
            if ((overflow && !overflow->empty())) {
                id = overflow->back();
                overflow->pop_back();
            } else {
                id = stack[--top];
            }
            const Node &node = nodes_[id];
            if (!node.bounds.overlaps(area))
                continue;
            if (node.leaf) {
                callback(node.payload);
                continue;
            }
            auto push = [&](std::uint32_t child) {
                if (child == kNull) return;
                if (top < 256) stack[top++] = child;
                else {
                    if (!overflow) overflow.emplace();
                    overflow->push_back(child);
                }
            };
            push(node.left);
            push(node.right);
        }
    }

    // Raycast with dynamic max-distance tightening (callback returns updated max_distance).
    template <class Callback>
    void raycast_clipped(Vec3 origin, Vec3 dir, float max_distance, Callback &&callback) const {
        if (root_ == kNull || max_distance < 0.0f)
            return;
        if (dir.x == 0 && dir.z == 0 && std::abs(dir.y) > 1e-12f) {
            raycast_nodes<1>(origin, dir, max_distance, callback);
            return;
        }
        if (dir.y == 0 && dir.z == 0 && std::abs(dir.x) > 1e-12f) {
            raycast_nodes<0>(origin, dir, max_distance, callback);
            return;
        }
        if (dir.x == 0 && dir.y == 0 && std::abs(dir.z) > 1e-12f) {
            raycast_nodes<2>(origin, dir, max_distance, callback);
            return;
        }
        raycast_nodes<3>(origin, dir, max_distance, callback);
    }

  private:
    struct Node {
        AABB bounds{};
        std::uint32_t parent{kNull};
        std::uint32_t left{kNull};
        std::uint32_t right{kNull};
        std::uint32_t payload{kNull};
        int height{-1};
        bool leaf{false};
    };

    std::vector<Node> nodes_;
    std::uint32_t root_{kNull};
    std::uint32_t free_list_{kNull};
    std::size_t proxy_count_{0};

    // Axis == 3 selects the full slab test. For axial rays two slab tests
    // reduce to point containment. Both paths visit the nearer child first.
    template <int Axis, class Callback>
    void raycast_nodes(Vec3 origin, Vec3 dir, float limit, Callback &callback) const {
        Vec3 inverse{};
        for (int i = 0; i < 3; ++i)
            if (std::abs(dir[i]) > 1e-12f) inverse[i] = 1.0f / dir[i];
        auto entry = [&](const AABB &b, float limit) {
            if constexpr (Axis < 3) {
                constexpr int u = (Axis + 1) % 3, v = (Axis + 2) % 3;
                if (origin[u] < b.min[u] || origin[u] > b.max[u] ||
                    origin[v] < b.min[v] || origin[v] > b.max[v]) return -1.0f;
                const float a = (b.min[Axis] - origin[Axis]) * inverse[Axis];
                const float z = (b.max[Axis] - origin[Axis]) * inverse[Axis];
                if (std::max(a, z) < 0 || std::min(a, z) > limit) return -1.0f;
                return std::max(0.0f, std::min(a, z));
            } else {
                float lower = 0.0f, upper = limit;
                for (int axis = 0; axis < 3; ++axis) {
                    if (std::abs(dir[axis]) <= 1.0e-12f) {
                        if (origin[axis] < b.min[axis] || origin[axis] > b.max[axis]) return -1.0f;
                    } else {
                        const float a = (b.min[axis] - origin[axis]) * inverse[axis];
                        const float z = (b.max[axis] - origin[axis]) * inverse[axis];
                        lower = std::max(lower, std::min(a, z));
                        upper = std::min(upper, std::max(a, z));
                        if (lower > upper) return -1.0f;
                    }
                }
                return lower;
            }
        };
        struct Pending { std::uint32_t id; float t; };
        // A stack of siblings cannot exceed the tree height.
        Pending local[64];
        std::optional<std::vector<Pending>> spill;
        Pending *stack = local;
        if (nodes_[root_].height > 64) {
            spill.emplace(nodes_[root_].height);
            stack = spill->data();
        }
        int count = 0;
        Pending cur{root_,entry(nodes_[root_].bounds, limit)};
        if (cur.t < 0) return;
        for (;;) {
            const Node &node = nodes_[cur.id];
            if (cur.t <= limit) {
                if (node.leaf) {
                    limit = std::min(limit,callback(node.payload,cur.t));
                } else {
                    const float l = entry(nodes_[node.left].bounds, limit);
                    const float r = entry(nodes_[node.right].bounds, limit);
                    if (l >= 0 && (r < 0 || l < r)) {
                        if (r >= 0) stack[count++] = {node.right,r};
                        cur = {node.left,l};
                        continue;
                    }
                    if (r >= 0) {
                        if (l >= 0) stack[count++] = {node.left,l};
                        cur = {node.right,r};
                        continue;
                    }
                }
            }
            if (count == 0) return;
            cur = stack[--count];
        }
    }

    std::uint32_t allocate_node() {
        if (free_list_ != kNull) {
            const std::uint32_t id = free_list_;
            free_list_ = nodes_[id].parent;
            nodes_[id] = Node{};
            return id;
        }
        const std::uint32_t id = static_cast<std::uint32_t>(nodes_.size());
        nodes_.push_back(Node{});
        return id;
    }

    void free_node(std::uint32_t id) {
        nodes_[id].parent = free_list_;
        nodes_[id].height = -1;
        nodes_[id].leaf = false;
        free_list_ = id;
    }

    void insert_leaf(std::uint32_t leaf) {
        if (root_ == kNull) {
            root_ = leaf;
            nodes_[root_].parent = kNull;
            return;
        }
        const AABB leaf_aabb = nodes_[leaf].bounds;
        std::uint32_t index = root_;
        while (!nodes_[index].leaf) {
            const std::uint32_t left = nodes_[index].left;
            const std::uint32_t right = nodes_[index].right;
            const float area = surface_area(nodes_[index].bounds);
            const AABB combined = merged(nodes_[index].bounds, leaf_aabb);
            const float combined_area = surface_area(combined);
            const float cost = 2.0f * combined_area;
            const float inheritance_cost = 2.0f * (combined_area - area);

            auto child_cost = [&](std::uint32_t child) {
                const AABB a = merged(leaf_aabb, nodes_[child].bounds);
                if (nodes_[child].leaf)
                    return surface_area(a) + inheritance_cost;
                return (surface_area(a) - surface_area(nodes_[child].bounds)) + inheritance_cost;
            };
            const float cost_left = child_cost(left);
            const float cost_right = child_cost(right);
            if (cost < cost_left && cost < cost_right)
                break;
            index = cost_left < cost_right ? left : right;
        }

        const std::uint32_t sibling = index;
        const std::uint32_t old_parent = nodes_[sibling].parent;
        const std::uint32_t new_parent = allocate_node();
        nodes_[new_parent].parent = old_parent;
        nodes_[new_parent].bounds = merged(leaf_aabb, nodes_[sibling].bounds);
        nodes_[new_parent].height = nodes_[sibling].height + 1;
        nodes_[new_parent].left = sibling;
        nodes_[new_parent].right = leaf;
        nodes_[new_parent].leaf = false;
        nodes_[sibling].parent = new_parent;
        nodes_[leaf].parent = new_parent;

        if (old_parent != kNull) {
            if (nodes_[old_parent].left == sibling)
                nodes_[old_parent].left = new_parent;
            else
                nodes_[old_parent].right = new_parent;
        } else {
            root_ = new_parent;
        }

        fix_upwards(new_parent);
    }

    void remove_leaf(std::uint32_t leaf) {
        if (leaf == root_) {
            root_ = kNull;
            return;
        }
        const std::uint32_t parent = nodes_[leaf].parent;
        const std::uint32_t grand_parent = nodes_[parent].parent;
        const std::uint32_t sibling =
            nodes_[parent].left == leaf ? nodes_[parent].right : nodes_[parent].left;

        if (grand_parent != kNull) {
            if (nodes_[grand_parent].left == parent)
                nodes_[grand_parent].left = sibling;
            else
                nodes_[grand_parent].right = sibling;
            nodes_[sibling].parent = grand_parent;
            free_node(parent);
            fix_upwards(grand_parent);
        } else {
            root_ = sibling;
            nodes_[sibling].parent = kNull;
            free_node(parent);
        }
    }

    void fix_upwards(std::uint32_t index) {
        while (index != kNull) {
            index = balance(index);
            const std::uint32_t left = nodes_[index].left;
            const std::uint32_t right = nodes_[index].right;
            nodes_[index].height = 1 + std::max(nodes_[left].height, nodes_[right].height);
            nodes_[index].bounds = merged(nodes_[left].bounds, nodes_[right].bounds);
            index = nodes_[index].parent;
        }
    }

    std::uint32_t balance(std::uint32_t ia) {
        Node &a = nodes_[ia];
        if (a.leaf || a.height < 2)
            return ia;
        const std::uint32_t ib = a.left;
        const std::uint32_t ic = a.right;
        const int diff = nodes_[ic].height - nodes_[ib].height;
        if (diff > 1) {
            const std::uint32_t ig = nodes_[ic].left;
            const std::uint32_t ih = nodes_[ic].right;
            nodes_[ic].left = ia;
            nodes_[ic].parent = a.parent;
            a.parent = ic;
            if (nodes_[ic].parent != kNull) {
                if (nodes_[nodes_[ic].parent].left == ia)
                    nodes_[nodes_[ic].parent].left = ic;
                else
                    nodes_[nodes_[ic].parent].right = ic;
            } else {
                root_ = ic;
            }
            if (nodes_[ig].height > nodes_[ih].height) {
                nodes_[ic].right = ig;
                a.right = ih;
                nodes_[ih].parent = ia;
                a.bounds = merged(nodes_[ib].bounds, nodes_[ih].bounds);
                nodes_[ic].bounds = merged(a.bounds, nodes_[ig].bounds);
                a.height = 1 + std::max(nodes_[ib].height, nodes_[ih].height);
                nodes_[ic].height = 1 + std::max(a.height, nodes_[ig].height);
            } else {
                nodes_[ic].right = ih;
                a.right = ig;
                nodes_[ig].parent = ia;
                a.bounds = merged(nodes_[ib].bounds, nodes_[ig].bounds);
                nodes_[ic].bounds = merged(a.bounds, nodes_[ih].bounds);
                a.height = 1 + std::max(nodes_[ib].height, nodes_[ig].height);
                nodes_[ic].height = 1 + std::max(a.height, nodes_[ih].height);
            }
            return ic;
        }
        if (diff < -1) {
            const std::uint32_t id = nodes_[ib].left;
            const std::uint32_t ie = nodes_[ib].right;
            nodes_[ib].left = ia;
            nodes_[ib].parent = a.parent;
            a.parent = ib;
            if (nodes_[ib].parent != kNull) {
                if (nodes_[nodes_[ib].parent].left == ia)
                    nodes_[nodes_[ib].parent].left = ib;
                else
                    nodes_[nodes_[ib].parent].right = ib;
            } else {
                root_ = ib;
            }
            if (nodes_[id].height > nodes_[ie].height) {
                nodes_[ib].right = id;
                a.left = ie;
                nodes_[ie].parent = ia;
                a.bounds = merged(nodes_[ic].bounds, nodes_[ie].bounds);
                nodes_[ib].bounds = merged(a.bounds, nodes_[id].bounds);
                a.height = 1 + std::max(nodes_[ic].height, nodes_[ie].height);
                nodes_[ib].height = 1 + std::max(a.height, nodes_[id].height);
            } else {
                nodes_[ib].right = ie;
                a.left = id;
                nodes_[id].parent = ia;
                a.bounds = merged(nodes_[ic].bounds, nodes_[id].bounds);
                nodes_[ib].bounds = merged(a.bounds, nodes_[ie].bounds);
                a.height = 1 + std::max(nodes_[ic].height, nodes_[id].height);
                nodes_[ib].height = 1 + std::max(a.height, nodes_[ie].height);
            }
            return ib;
        }
        return ia;
    }
};

// Compact SAH-built 3D static BVH for large static worlds and fast queries.
class StaticBvh3D {
  public:
    struct Leaf {
        AABB bounds{};
        Vec3 center{};
        std::uint32_t body{0};
        std::uint32_t fixture{0xffffffffu};
    };
    struct Node {
        AABB bounds{};
        std::uint32_t first{0};
        std::uint32_t second{0};
        std::uint32_t count{0};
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

    template <class Callback>
    void query(const AABB &area, Callback &&callback) const {
        if (nodes_.empty())
            return;
        std::uint32_t stack[64];
        std::vector<std::uint32_t> spill;
        std::size_t top = 0;
        stack[top++] = 0;
        while (top > 0 || !spill.empty()) {
            const std::uint32_t idx = !spill.empty() ? spill.back() : stack[--top];
            if (!spill.empty()) spill.pop_back();
            const Node &n = nodes_[idx];
            if (!n.bounds.overlaps(area))
                continue;
            if (n.count > 0) {
                for (std::uint32_t k = 0; k < n.count; ++k) {
                    const Leaf &leaf = leaves_[n.first + k];
                    if (leaf.bounds.overlaps(area))
                        callback(leaf.body, leaf.fixture);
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

    template <class Callback>
    void raycast_clipped(Vec3 origin, Vec3 dir, float limit, Callback &&callback) const {
        if (nodes_.empty() || limit < 0.0f)
            return;
        Vec3 inv{};
        bool par[3]{};
        for (int a = 0; a < 3; ++a) {
            par[a] = std::abs(dir[a]) <= 1.0e-12f;
            inv[a] = par[a] ? 0.0f : 1.0f / dir[a];
        }
        auto entry = [&](const AABB &b) -> float {
            float lo = 0.0f, hi = limit;
            for (int a = 0; a < 3; ++a) {
                if (par[a]) {
                    if (origin[a] < b.min[a] || origin[a] > b.max[a]) return -1.0f;
                } else {
                    const float t0 = (b.min[a] - origin[a]) * inv[a];
                    const float t1 = (b.max[a] - origin[a]) * inv[a];
                    lo = std::max(lo, std::min(t0, t1));
                    hi = std::min(hi, std::max(t0, t1));
                    if (lo > hi) return -1.0f;
                }
            }
            return lo;
        };
        const float root_t = entry(nodes_[0].bounds);
        if (root_t < 0.0f)
            return;
        struct Pending { std::uint32_t id; float t; };
        Pending stack[64];
        std::vector<Pending> spill;
        std::size_t count = 0;
        Pending cur{0, root_t};
        for (;;) {
            if (cur.t <= limit) {
                const Node &n = nodes_[cur.id];
                if (n.count > 0) {
                    for (std::uint32_t k = 0; k < n.count; ++k) {
                        const Leaf &leaf = leaves_[n.first + k];
                        const float lt = entry(leaf.bounds);
                        if (lt < 0.0f || lt > limit) continue;
                        limit = std::min(limit, callback(leaf.body, leaf.fixture, lt));
                    }
                } else {
                    const float l = entry(nodes_[n.first].bounds);
                    const float r = entry(nodes_[n.second].bounds);
                    if (l >= 0.0f && (r < 0.0f || l <= r)) {
                        if (r >= 0.0f) {
                            if (count < 64) stack[count++] = {n.second, r};
                            else spill.push_back({n.second, r});
                        }
                        cur = {n.first, l};
                        continue;
                    }
                    if (r >= 0.0f) {
                        if (l >= 0.0f) {
                            if (count < 64) stack[count++] = {n.first, l};
                            else spill.push_back({n.first, l});
                        }
                        cur = {n.second, r};
                        continue;
                    }
                }
            }
            if (!spill.empty()) {
                cur = spill.back();
                spill.pop_back();
            } else if (count > 0) {
                cur = stack[--count];
            } else {
                return;
            }
        }
    }

  private:
    static constexpr std::uint32_t kLeafMax = 2;

    std::uint32_t build_recursive(std::uint32_t begin, std::uint32_t end) {
        const std::uint32_t idx = static_cast<std::uint32_t>(nodes_.size());
        nodes_.emplace_back();
        AABB bounds = leaves_[begin].bounds;
        AABB cbounds{leaves_[begin].center, leaves_[begin].center};
        for (std::uint32_t i = begin + 1; i < end; ++i) {
            bounds = merged(bounds, leaves_[i].bounds);
            cbounds.encapsulate(leaves_[i].center);
        }
        nodes_[idx].bounds = bounds;
        const std::uint32_t count = end - begin;
        if (count <= kLeafMax) {
            nodes_[idx].first = begin;
            nodes_[idx].count = count;
            return idx;
        }
        const Vec3 ext = cbounds.max - cbounds.min;
        int axis = ext.y > ext.x ? 1 : 0;
        if (ext.z > ext[axis]) axis = 2;
        std::uint32_t mid = begin + count / 2;
        if (ext[axis] > 1.0e-6f) {
            constexpr int kBins = 8;
            struct Bin {
                AABB box = AABB::empty();
                std::uint32_t count{0};
            };
            Bin bins[kBins]{};
            const float scale = float(kBins) / ext[axis];
            const float base = cbounds.min[axis];
            for (std::uint32_t i = begin; i < end; ++i) {
                int b = std::clamp(int((leaves_[i].center[axis] - base) * scale), 0, kBins - 1);
                bins[b].box = bins[b].count ? merged(bins[b].box, leaves_[i].bounds) : leaves_[i].bounds;
                ++bins[b].count;
            }
            float left_area[kBins - 1]{};
            std::uint32_t left_count[kBins - 1]{};
            AABB acc = AABB::empty();
            std::uint32_t acc_n = 0;
            for (int i = 0; i < kBins - 1; ++i) {
                if (bins[i].count) {
                    acc = acc_n ? merged(acc, bins[i].box) : bins[i].box;
                    acc_n += bins[i].count;
                }
                left_area[i] = acc_n ? surface_area(acc) : 0.0f;
                left_count[i] = acc_n;
            }
            float best_cost = std::numeric_limits<float>::max();
            int best_split = -1;
            acc = AABB::empty();
            acc_n = 0;
            for (int i = kBins - 1; i >= 1; --i) {
                if (bins[i].count) {
                    acc = acc_n ? merged(acc, bins[i].box) : bins[i].box;
                    acc_n += bins[i].count;
                }
                if (left_count[i - 1] > 0 && acc_n > 0) {
                    const float cost = left_area[i - 1] * float(left_count[i - 1]) +
                                       surface_area(acc) * float(acc_n);
                    if (cost < best_cost) {
                        best_cost = cost;
                        best_split = i;
                    }
                }
            }
            if (best_split > 0) {
                const float pos = base + ext[axis] * (float(best_split) / float(kBins));
                auto it = std::partition(leaves_.begin() + begin, leaves_.begin() + end,
                                         [&](const Leaf &l) { return l.center[axis] < pos; });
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
        nodes_[idx].first = left;
        nodes_[idx].second = right;
        nodes_[idx].count = 0;
        return idx;
    }

    std::vector<Node> nodes_;
    std::vector<Leaf> leaves_;
};

} // namespace butter::physics3d
