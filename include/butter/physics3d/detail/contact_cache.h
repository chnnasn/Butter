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
    Vec3 normal{0.0f, 1.0f, 0.0f};
    Vec3 tangent1{1.0f, 0.0f, 0.0f};
    Vec3 tangent2{0.0f, 0.0f, 1.0f};
    int count{0};
    CachedPoint points[4]{};
    std::uint64_t last_epoch{0};
};

class ContactCache {
  public:
    void clear() { map_.clear(); }
    std::size_t size() const { return map_.size(); }

    const CachedContact *find(const ContactKey &key) const {
        const auto it = map_.find(key);
        return it == map_.end() ? nullptr : &it->second;
    }

    CachedContact &upsert(const ContactKey &key) { return map_[key]; }

    void erase(const ContactKey &key) { map_.erase(key); }

    template <class Pred>
    void erase_if(Pred &&pred) {
        for (auto it = map_.begin(); it != map_.end();) {
            if (pred(it->first, it->second))
                it = map_.erase(it);
            else
                ++it;
        }
    }

    void prune_stale(std::uint64_t current_epoch, std::uint64_t max_age = 2) {
        for (auto it = map_.begin(); it != map_.end();) {
            if (current_epoch > it->second.last_epoch + max_age)
                it = map_.erase(it);
            else
                ++it;
        }
    }

  private:
    std::unordered_map<ContactKey, CachedContact, ContactKeyHash> map_;
};

} // namespace butter::physics3d
