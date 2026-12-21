#pragma once

#include "butter/physics3d/shapes.h"
#include "butter/physics3d/softness.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace butter::physics3d {

using ContactKey = std::array<std::uintptr_t, 4>; // {body_a, body_b, fixture_a, fixture_b}

struct ContactKeyHash {
    std::size_t operator()(const ContactKey &k) const noexcept {
        std::uint64_t h = 0x9e3779b97f4a7c15ull;
        for (auto v : k)
            h ^= static_cast<std::uint64_t>(v) + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
        return static_cast<std::size_t>(h);
    }
};

struct ContactPointHot {
    Vec3 ra{};
    Vec3 rb{};
    float normal_mass{0.0f};
    float t1_mass{0.0f};
    float t2_mass{0.0f};
    float bias{0.0f};
    float normal_impulse{0.0f};
    float t1_impulse{0.0f};
    float t2_impulse{0.0f};
    float mass_scale{1.0f};
    float impulse_scale{0.0f};
};

struct ContactPointCold {
    Vec3 world_point{};
    Vec3 local_a{};
    Vec3 local_b{};
    float penetration{0.0f};
    std::uint32_t feature_id{0};
};

struct ContactPoints {
    std::vector<ContactPointHot> hot;
    std::vector<ContactPointCold> cold;

    void clear() {
        hot.clear();
        cold.clear();
    }
    void reserve(std::size_t n) {
        hot.reserve(n);
        cold.reserve(n);
    }
    std::size_t push(const ContactPointHot &h, const ContactPointCold &c) {
        const std::size_t idx = hot.size();
        hot.push_back(h);
        cold.push_back(c);
        return idx;
    }
};

struct CachedPoint {
    Vec3 position{};
    Vec3 local_a{};
    Vec3 local_b{};
    std::uint32_t feature_id{0};
    float normal_impulse{0.0f};
    float t1_impulse{0.0f};
    float t2_impulse{0.0f};
};

struct CachedContact {
    float impulse_dt{};
    Transform detected_a{}, detected_b{};
    std::uint64_t geometry_a{}, geometry_b{};
    Manifold detected{};
    float detected_margin{};
    Vec3 normal{0.0f, 1.0f, 0.0f};
    Vec3 tangent1{1.0f, 0.0f, 0.0f};
    Vec3 tangent2{0.0f, 0.0f, 1.0f};
    int count{0};
    CachedPoint points[4]{};
    std::uint64_t last_epoch{0};
};

class ContactCache {
  public:
    void clear() {
        map_.clear();
        recycled_.clear();
    }
    std::size_t size() const { return map_.size(); }

    CachedContact *find(const ContactKey &key) {
        const auto it = map_.find(key);
        return it == map_.end() ? nullptr : &it->second;
    }
    const CachedContact *find(const ContactKey &key) const {
        const auto it = map_.find(key);
        return it == map_.end() ? nullptr : &it->second;
    }

    CachedContact &upsert(const ContactKey &key) {
        if (recycled_.empty()) return map_[key];
        const auto existing = map_.find(key);
        if (existing != map_.end()) return existing->second;
        auto node = std::move(recycled_.back());
        recycled_.pop_back();
        node.key() = key;
        node.mapped() = {};
        return map_.insert(std::move(node)).position->second;
    }

    void erase(const ContactKey &key) {
        const auto it = map_.find(key);
        if (it != map_.end()) recycled_.push_back(map_.extract(it));
    }

    template <class Pred>
    void erase_if(Pred &&pred) {
        for (auto it = map_.begin(); it != map_.end();) {
            auto entry = it++;
            if (pred(entry->first, entry->second)) recycled_.push_back(map_.extract(entry));
        }
    }

    void prune_stale(std::uint64_t current_epoch, std::uint64_t max_age = 2) {
        erase_if([&](const ContactKey &, const CachedContact &c) { return current_epoch > c.last_epoch + max_age; });
    }

  private:
    using Map = std::unordered_map<ContactKey, CachedContact, ContactKeyHash>;
    Map map_;
    std::vector<Map::node_type> recycled_;
};

} // namespace butter::physics3d
