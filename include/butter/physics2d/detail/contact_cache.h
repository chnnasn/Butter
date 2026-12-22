#pragma once

#include "butter/physics2d/detail/body.h"
#include "butter/physics2d/shapes.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace butter::physics2d::detail {

struct ConstraintPoint {
    Vec2 local_a{}, local_b{};
    float normal_impulse{}, tangent_impulse{}, target{};
    unsigned feature{};
};

using ContactKey = std::array<std::uintptr_t, 4>;

struct ContactPointHot {
    float normal_impulse{}, tangent_impulse{}, target{};
};

// Structure-of-arrays storage for every live contact point. The solver sweeps
// the whole point set twice per window with `solver_iterations` each, and what
// that sweep touches splits cleanly into hot solver state and cold geometry.
struct ContactPoints {
    using Hot = ContactPointHot;
    struct Point {
        Vec2 &local_a;
        Vec2 &local_b;
        float &normal_impulse;
        float &tangent_impulse;
        float &target;
        unsigned &feature;
    };
    struct ConstPoint {
        const Vec2 &local_a;
        const Vec2 &local_b;
        const float &normal_impulse;
        const float &tangent_impulse;
        const float &target;
        const unsigned &feature;
    };
    std::vector<Vec2> local_a, local_b;
    std::vector<Hot> hot;
    std::vector<unsigned> feature;
    void clear() {
        local_a.clear();
        local_b.clear();
        hot.clear();
        feature.clear();
    }
    std::size_t size() const { return local_a.size(); }
    void reserve(std::size_t count) {
        local_a.reserve(count);
        local_b.reserve(count);
        hot.reserve(count);
        feature.reserve(count);
    }
    void push(const ConstraintPoint &point) {
        local_a.push_back(point.local_a);
        local_b.push_back(point.local_b);
        hot.push_back({point.normal_impulse, point.tangent_impulse, point.target});
        feature.push_back(point.feature);
    }
    ConstraintPoint value(std::size_t index) const {
        return {local_a[index],      local_b[index],   hot[index].normal_impulse,
                hot[index].tangent_impulse, hot[index].target, feature[index]};
    }
    Point at(std::size_t index) {
        return {local_a[index],      local_b[index],          hot[index].normal_impulse,
                hot[index].tangent_impulse, hot[index].target,        feature[index]};
    }
    ConstPoint at(std::size_t index) const {
        return {local_a[index],      local_b[index],          hot[index].normal_impulse,
                hot[index].tangent_impulse, hot[index].target,        feature[index]};
    }
};

struct Constraint {
    ContactKey key{};
    Body *a{}, *b{};
    Vec2 normal{}, local_normal{};
    float friction{};
    float projection_radius_a{}, projection_radius_b{};
    int count{};
    int point_begin{};
    std::size_t cache_slot{std::size_t(-1)};
    const Shape *shape_a{}, *shape_b{};
    // Content hashes captured when the constraint was built, so the cache
    // never has to re-hash an outline while saving or validating it.
    std::uint64_t shape_hash_a{}, shape_hash_b{};
    // Whether each endpoint used its legacy single shape when the key was
    // built. A change here makes the stored fixture tokens meaningless.
    bool default_a{}, default_b{};
    Transform fixture_a{}, fixture_b{};
    Transform detected_a{}, detected_b{};
    Contact contact{};
    Manifold manifold{};
    bool event_contact{};
    bool circle_circle{};
    float circle_arm_a{}, circle_arm_b{};
};

struct CachedContact {
    Constraint c{};
    // Warm-start snapshot of the contact points. The live points live in the
    // SoA store, which is rebuilt every detection pass, so the cache keeps its
    // own compact copy (never more than two points).
    ConstraintPoint points[2]{};
    float dt{};
    std::size_t generation{};
    // Content signatures instead of shape snapshots. Storing `Shape` by value
    // deep-copied every outline (a Mesh copied all of its triangles) twice per
    // contact per step, and comparing them walked all vertices.
    std::uint64_t shape_hash_a{}, shape_hash_b{};
    Transform transform_a{}, transform_b{};
};

struct FlatContactSlot {
    static constexpr std::uint8_t Empty = 0;
    static constexpr std::uint8_t Tombstone = 1;
    static constexpr std::uint8_t Occupied = 2;
    ContactKey key{};
    CachedContact value{};
    std::uint8_t state{Empty};
};

// Open-addressed contact cache. Defined at namespace scope so `CachedContact`
// and `FlatContactSlot` are complete before `FlatContactCache` methods are
// parsed (strict GCC nested-class NSDMI conformance).
class FlatContactCache {
  public:
    enum : std::uint8_t {
        Empty = FlatContactSlot::Empty,
        Tombstone = FlatContactSlot::Tombstone,
        Occupied = FlatContactSlot::Occupied
    };
    using Slot = FlatContactSlot;

    std::size_t size() const { return size_; }
    std::size_t capacity() const { return slots_.size(); }
    void clear() {
        slots_.clear();
        size_ = 0;
        tombstones_ = 0;
    }
    bool contains(const ContactKey &key) const {
        const auto *entry = find(key);
        return entry && entry->c.a;
    }
    CachedContact *find(const ContactKey &key) {
        auto *slot = find_slot(key);
        return slot ? &slot->value : nullptr;
    }
    const CachedContact *find(const ContactKey &key) const {
        return const_cast<FlatContactCache *>(this)->find(key);
    }
    // Insert-or-get. The value is default constructed on first use.
    CachedContact &operator[](const ContactKey &key) {
        std::size_t hint = std::size_t(-1);
        return acquire(key, hint);
    }
    // A cached index is only a hint: topology edits and rehashing can move
    // the record. Validate its key before taking the hash-free path.
    CachedContact &acquire(const ContactKey &key, std::size_t &hint) {
        if (hint < slots_.size() && slots_[hint].state == Occupied && slots_[hint].key == key)
            return slots_[hint].value;
        if (auto *slot = find_slot(key)) {
            hint = std::size_t(slot - slots_.data());
            return slot->value;
        }
        if (slots_.empty()) grow(64);
        else if ((size_ + tombstones_ + 1) * 10 >= slots_.size() * 7)
            grow((size_ + 1) * 10 >= slots_.size() * 7 ? slots_.size() * 2 : slots_.size());
        auto &slot = insert(key);
        hint = std::size_t(&slot - slots_.data());
        return slot.value;
    }
    template <class Predicate> void erase_if(Predicate predicate) {
        for (Slot &slot : slots_)
            if (slot.state == Occupied && predicate(slot.key, slot.value)) {
                slot.state = Tombstone;
                slot.value = CachedContact{};
                --size_;
                ++tombstones_;
            }
    }
    template <class Visitor> void each(Visitor visitor) {
        for (Slot &slot : slots_)
            if (slot.state == Occupied)
                visitor(slot.key, slot.value);
    }
    template <class Visitor> void each(Visitor visitor) const {
        for (const Slot &slot : slots_)
            if (slot.state == Occupied)
                visitor(slot.key, slot.value);
    }

  private:
    Slot *find_slot(const ContactKey &key) {
        if (slots_.empty())
            return nullptr;
        auto index = slot_of(key);
        for (std::size_t probe = 0; probe < slots_.size(); ++probe) {
            Slot &slot = slots_[index];
            if (slot.state == Empty)
                return nullptr;
            if (slot.state == Occupied && slot.key == key)
                return &slot;
            index = (index + 1) & (slots_.size() - 1);
        }
        return nullptr;
    }
    static std::uint64_t hash_key(const ContactKey &key) {
        std::uint64_t h = 1469598103934665603ull;
        for (auto word : key) {
            h ^= std::uint64_t(word);
            h *= 1099511628211ull;
        }
        h ^= h >> 29;
        h *= 0xbf58476d1ce4e5b9ull;
        h ^= h >> 32;
        return h;
    }
    std::size_t slot_of(const ContactKey &key) const {
        return std::size_t(hash_key(key) & (slots_.size() - 1));
    }
    Slot &insert(const ContactKey &key) {
        std::size_t index = slot_of(key);
        Slot *reusable = nullptr;
        for (;;) {
            Slot &slot = slots_[index];
            if (slot.state == Occupied) {
                if (slot.key == key)
                    return slot;
            } else if (slot.state == Tombstone) {
                if (!reusable)
                    reusable = &slot;
            } else
                break;
            index = (index + 1) & (slots_.size() - 1);
        }
        // Prefer a tombstone already scanned: it keeps probe chains short.
        if (reusable) {
            reusable->key = key;
            reusable->value = CachedContact{};
            reusable->state = Occupied;
            --tombstones_;
            ++size_;
            return *reusable;
        }
        Slot &slot = slots_[index];
        slot.key = key;
        slot.value = CachedContact{};
        slot.state = Occupied;
        ++size_;
        return slot;
    }
    void grow(std::size_t capacity) {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(capacity, Slot{});
        size_ = 0;
        tombstones_ = 0;
        for (Slot &slot : old)
            if (slot.state == Occupied) {
                Slot &target = insert(slot.key);
                target.value = std::move(slot.value);
            }
    }
    std::vector<Slot> slots_;
    std::size_t size_{};
    std::size_t tombstones_{};
};

} // namespace butter::physics2d::detail
