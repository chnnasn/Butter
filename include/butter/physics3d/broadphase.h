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
        const AABB fat = fatten(bounds, margin);
        const AABB huge = fatten(fat, margin * 4.0f);
        if (contains(nodes_[id].bounds, bounds) && contains(huge, nodes_[id].bounds))
            return false;
        remove_leaf(id);
        AABB swept = fat;
        const Vec3 predict = displacement * 2.0f;
        if (predict.x < 0.0f) swept.min.x += predict.x; else swept.max.x += predict.x;
        if (predict.y < 0.0f) swept.min.y += predict.y; else swept.max.y += predict.y;
        if (predict.z < 0.0f) swept.min.z += predict.z; else swept.max.z += predict.z;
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
        const Vec3 inv_dir{
            std::abs(dir.x) > 1.0e-12f ? 1.0f / dir.x : std::numeric_limits<float>::infinity(),
            std::abs(dir.y) > 1.0e-12f ? 1.0f / dir.y : std::numeric_limits<float>::infinity(),
            std::abs(dir.z) > 1.0e-12f ? 1.0f / dir.z : std::numeric_limits<float>::infinity(),
        };
        auto ray_box_entry = [&](const AABB &b, float limit, float &entry) -> bool {
            float tmin = 0.0f;
            float tmax = limit;
            for (int axis = 0; axis < 3; ++axis) {
                const float o = origin[axis];
                const float d = dir[axis];
                const float lo = b.min[axis];
                const float hi = b.max[axis];
                if (std::abs(d) <= 1.0e-12f) {
                    if (o < lo || o > hi)
                        return false;
                } else {
                    float t1 = (lo - o) * inv_dir[axis];
                    float t2 = (hi - o) * inv_dir[axis];
                    if (t1 > t2) std::swap(t1, t2);
                    tmin = std::max(tmin, t1);
                    tmax = std::min(tmax, t2);
                    if (tmin > tmax)
                        return false;
                }
            }
            entry = tmin;
            return true;
        };

        struct Entry {
            std::uint32_t id;
            float t;
        };
        Entry stack[256];
        std::optional<std::vector<Entry>> overflow;
        std::size_t top = 0;
        float root_t = 0.0f;
        if (!ray_box_entry(nodes_[root_].bounds, max_distance, root_t))
            return;
        stack[top++] = {root_, root_t};

        while (top > 0 || (overflow && !overflow->empty())) {
            Entry cur;
            if ((overflow && !overflow->empty())) {
                cur = overflow->back();
                overflow->pop_back();
            } else {
                cur = stack[--top];
            }
            if (cur.t > max_distance)
                continue;
            const Node &node = nodes_[cur.id];
            if (node.leaf) {
                max_distance = std::min(max_distance, callback(node.payload, cur.t));
                continue;
            }
            float tl = 0.0f, tr = 0.0f;
            const bool hl = node.left != kNull && ray_box_entry(nodes_[node.left].bounds, max_distance, tl);
            const bool hr = node.right != kNull && ray_box_entry(nodes_[node.right].bounds, max_distance, tr);
            auto push = [&](std::uint32_t cid, float ct) {
                if (top < 256) stack[top++] = {cid, ct};
                else {
                    if (!overflow) overflow.emplace();
                    overflow->push_back({cid, ct});
                }
            };
            if (hl && hr) {
                if (tl < tr) {
                    push(node.right, tr);
                    push(node.left, tl);
                } else {
                    push(node.left, tl);
                    push(node.right, tr);
                }
            } else if (hl) {
                push(node.left, tl);
            } else if (hr) {
                push(node.right, tr);
            }
        }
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

} // namespace butter::physics3d
