#pragma once

#include "butter/physics3d/shapes.h"
#include "butter/physics3d/softness.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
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

// Open-addressed flat contact cache matching physics2d::detail::FlatContactCache:
// eliminates per-entry heap node allocations and pointer chasing in dense 3D scenes.
class ContactCache {
  public:
    enum : std::uint8_t { Empty = 0, Tombstone = 1, Occupied = 2 };
    struct Slot {
        ContactKey key{};
        CachedContact value{};
        std::uint8_t state{Empty};
    };

    void clear() {
        slots_.clear();
        size_ = 0;
        tombstones_ = 0;
    }
    std::size_t size() const { return size_; }

    CachedContact *find(const ContactKey &key) {
        auto *slot = find_slot(key);
        return slot ? &slot->value : nullptr;
    }
    const CachedContact *find(const ContactKey &key) const {
        return const_cast<ContactCache *>(this)->find(key);
    }

    CachedContact &upsert(const ContactKey &key) {
        if (auto *slot = find_slot(key))
            return slot->value;
        if (slots_.empty())
            grow(64);
        else if ((size_ + tombstones_ + 1) * 10 >= slots_.size() * 7)
            grow((size_ + 1) * 10 >= slots_.size() * 7 ? slots_.size() * 2 : slots_.size());
        return insert(key).value;
    }

    void erase(const ContactKey &key) {
        if (auto *slot = find_slot(key)) {
            slot->state = Tombstone;
            slot->value = CachedContact{};
            --size_;
            ++tombstones_;
        }
    }

    template <class Pred>
    void erase_if(Pred &&pred) {
        for (Slot &slot : slots_) {
            if (slot.state == Occupied && pred(slot.key, slot.value)) {
                slot.state = Tombstone;
                slot.value = CachedContact{};
                --size_;
                ++tombstones_;
            }
        }
    }

    void prune_stale(std::uint64_t current_epoch, std::uint64_t max_age = 2) {
        erase_if([&](const ContactKey &, const CachedContact &c) { return current_epoch > c.last_epoch + max_age; });
    }
    template <class Visitor>
    void each(Visitor &&visitor) const {
        for (const Slot &slot : slots_) {
            if (slot.state == Occupied)
                visitor(slot.key, slot.value);
        }
    }

  private:
    static std::uint64_t hash_key(const ContactKey &k) noexcept {
        std::uint64_t h = 1469598103934665603ull;
        for (auto v : k) {
            h ^= static_cast<std::uint64_t>(v);
            h *= 1099511628211ull;
        }
        h ^= h >> 29;
        h *= 0xbf58476d1ce4e5b9ull;
        h ^= h >> 32;
        return h;
    }
    std::size_t slot_of(const ContactKey &k) const noexcept {
        return static_cast<std::size_t>(hash_key(k) & (slots_.size() - 1));
    }
    Slot *find_slot(const ContactKey &key) {
        if (slots_.empty())
            return nullptr;
        std::size_t idx = slot_of(key);
        const std::size_t mask = slots_.size() - 1;
        for (std::size_t probe = 0; probe < slots_.size(); ++probe) {
            Slot &s = slots_[idx];
            if (s.state == Empty)
                return nullptr;
            if (s.state == Occupied && s.key == key)
                return &s;
            idx = (idx + 1) & mask;
        }
        return nullptr;
    }
    Slot &insert(const ContactKey &key) {
        std::size_t idx = slot_of(key);
        const std::size_t mask = slots_.size() - 1;
        Slot *reusable = nullptr;
        for (;;) {
            Slot &s = slots_[idx];
            if (s.state == Occupied) {
                if (s.key == key)
                    return s;
            } else if (s.state == Tombstone) {
                if (!reusable)
                    reusable = &s;
            } else {
                break;
            }
            idx = (idx + 1) & mask;
        }
        if (reusable) {
            reusable->key = key;
            reusable->value = CachedContact{};
            reusable->state = Occupied;
            --tombstones_;
            ++size_;
            return *reusable;
        }
        Slot &s = slots_[idx];
        s.key = key;
        s.value = CachedContact{};
        s.state = Occupied;
        ++size_;
        return s;
    }
    void grow(std::size_t cap) {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(cap, Slot{});
        size_ = 0;
        tombstones_ = 0;
        for (Slot &s : old) {
            if (s.state == Occupied) {
                Slot &dst = insert(s.key);
                dst.value = std::move(s.value);
            }
        }
    }

    std::vector<Slot> slots_;
    std::size_t size_{0};
    std::size_t tombstones_{0};
};

} // namespace butter::physics3d
