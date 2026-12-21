#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <type_traits>
#include <utility>
#include <vector>

namespace butter::core {

// 32-layer symmetric collision matrix with pair ignore lists and fluent API.
class CollisionMatrix {
  public:
    static constexpr std::uint32_t kMaxLayers = 32;

    CollisionMatrix() noexcept { reset(); }

    void reset() noexcept { masks_.fill(0xffffffffu); ignored_pairs_.clear(); }

    CollisionMatrix &enable(std::uint32_t layer_a, std::uint32_t layer_b) noexcept {
        if (layer_a < kMaxLayers && layer_b < kMaxLayers) {
            masks_[layer_a] |= (1u << layer_b);
            masks_[layer_b] |= (1u << layer_a);
        }
        return *this;
    }

    CollisionMatrix &disable(std::uint32_t layer_a, std::uint32_t layer_b) noexcept {
        if (layer_a < kMaxLayers && layer_b < kMaxLayers) {
            masks_[layer_a] &= ~(1u << layer_b);
            masks_[layer_b] &= ~(1u << layer_a);
        }
        return *this;
    }

    bool can_collide(std::uint32_t layer_a, std::uint32_t layer_b) const noexcept {
        if (layer_a >= kMaxLayers || layer_b >= kMaxLayers)
            return false;
        return (masks_[layer_a] & (1u << layer_b)) != 0;
    }

    std::uint32_t mask_for(std::uint32_t layer) const noexcept {
        return layer < kMaxLayers ? masks_[layer] : 0u;
    }

    static constexpr std::uint32_t layer_bit(std::uint32_t layer) noexcept {
        return layer < kMaxLayers ? (1u << layer) : 0u;
    }

    // Apply layer bit & mask directly to any Body or Fixture exposing set_filter(group, mask).
    template <typename Target>
    void apply_layer(Target &target, std::uint32_t layer) const {
        if (layer < kMaxLayers)
            target.set_filter(layer_bit(layer), mask_for(layer));
    }

    // Explicit pair ignore support (body pointers or fixture pointers).
    CollisionMatrix &ignore_pair(const void *a, const void *b) {
        const auto key = make_pair_key(a, b);
        auto it = std::lower_bound(ignored_pairs_.begin(), ignored_pairs_.end(), key);
        if (it == ignored_pairs_.end() || *it != key)
            ignored_pairs_.insert(it, key);
        return *this;
    }

    CollisionMatrix &unignore_pair(const void *a, const void *b) {
        const auto key = make_pair_key(a, b);
        auto it = std::lower_bound(ignored_pairs_.begin(), ignored_pairs_.end(), key);
        if (it != ignored_pairs_.end() && *it == key)
            ignored_pairs_.erase(it);
        return *this;
    }

    bool is_pair_ignored(const void *a, const void *b) const noexcept {
        if (ignored_pairs_.empty())
            return false;
        const auto key = make_pair_key(a, b);
        return std::binary_search(ignored_pairs_.begin(), ignored_pairs_.end(), key);
    }

    // Check fixture pair against both layer bitmasks and ignored pairs.
    template <typename FixtureT>
    bool allows(const FixtureT &a, const FixtureT &b) const noexcept {
        if (is_pair_ignored(a.body, b.body) || is_pair_ignored(&a, &b))
            return false;
        const std::uint32_t ga = a.collision_group;
        const std::uint32_t gb = b.collision_group;
        for (std::uint32_t la = 0; la < kMaxLayers; ++la) {
            if (!(ga & (1u << la)))
                continue;
            if ((masks_[la] & gb) != 0)
                return true;
        }
        return false;
    }

    template <typename FixtureT>
    std::function<bool(const FixtureT &, const FixtureT &)> as_contact_filter() const {
        return [this](const FixtureT &a, const FixtureT &b) { return this->allows(a, b); };
    }

  private:
    static std::pair<std::uintptr_t, std::uintptr_t> make_pair_key(const void *a, const void *b) noexcept {
        const auto pa = reinterpret_cast<std::uintptr_t>(a);
        const auto pb = reinterpret_cast<std::uintptr_t>(b);
        return pa <= pb ? std::pair{pa, pb} : std::pair{pb, pa};
    }

    std::array<std::uint32_t, kMaxLayers> masks_{};
    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> ignored_pairs_;
};

// Fluent query filter builder compatible with both physics2d::World and physics3d::World.
struct QueryFilterBuilder {
    std::uint32_t mask{0xffffffffu};
    bool triggers{true};
    bool dynamic_only{false};
    bool static_only{false};
    std::vector<const void *> ignored;

    QueryFilterBuilder &layer_mask(std::uint32_t m) noexcept { mask = m; return *this; }
    QueryFilterBuilder &include_triggers(bool v) noexcept { triggers = v; return *this; }
    QueryFilterBuilder &only_dynamic() noexcept { dynamic_only = true; static_only = false; return *this; }
    QueryFilterBuilder &only_static() noexcept { static_only = true; dynamic_only = false; return *this; }

    template <typename BodyT>
        requires(!std::is_pointer_v<BodyT>)
    QueryFilterBuilder &ignore(const BodyT &body) {
        ignored.push_back(&body);
        return *this;
    }
    QueryFilterBuilder &ignore(const void *ptr) {
        if (ptr) ignored.push_back(ptr);
        return *this;
    }

    template <typename BodyT, typename FixtureT>
    std::function<bool(const BodyT &, const FixtureT *)> build() const {
        auto copy = *this;
        return [copy](const BodyT &b, const FixtureT *f) -> bool {
            for (const void *p : copy.ignored)
                if (p == &b || (f && p == f))
                    return false;
            const bool is_trig = f ? f->trigger : b.trigger;
            if (!copy.triggers && is_trig)
                return false;
            if (copy.dynamic_only && b.type != decltype(b.type)::Dynamic)
                return false;
            if (copy.static_only && b.type != decltype(b.type)::Static)
                return false;
            const std::uint32_t group = f ? f->collision_group : b.collision_group;
            return (group & copy.mask) != 0;
        };
    }
};

} // namespace butter::core
