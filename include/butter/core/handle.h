#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

namespace butter::core {

// Generational 64-bit stable handle: safe across slot reuse and destruction.
template <typename Tag>
struct Handle {
    static constexpr std::uint32_t kInvalidIndex = 0xffffffffu;

    std::uint32_t index{kInvalidIndex};
    std::uint32_t generation{0};

    constexpr bool valid() const noexcept { return index != kInvalidIndex; }
    explicit constexpr operator bool() const noexcept { return valid(); }

    constexpr std::uint64_t pack() const noexcept {
        return (static_cast<std::uint64_t>(generation) << 32) | static_cast<std::uint64_t>(index);
    }
    static constexpr Handle unpack(std::uint64_t bits) noexcept {
        return {static_cast<std::uint32_t>(bits & 0xffffffffu),
                static_cast<std::uint32_t>(bits >> 32)};
    }

    friend constexpr bool operator==(Handle, Handle) = default;
    friend constexpr bool operator<(Handle a, Handle b) noexcept { return a.pack() < b.pack(); }
};

struct BodyTag {};
struct FixtureTag {};
struct JointTag {};
struct CharacterTag {};

using BodyHandle = Handle<BodyTag>;
using FixtureHandle = Handle<FixtureTag>;
using JointHandle = Handle<JointTag>;
using CharacterHandle = Handle<CharacterTag>;

template <typename Tag>
struct HandleHash {
    std::size_t operator()(Handle<Tag> h) const noexcept {
        std::uint64_t x = h.pack();
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdull;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ull;
        x ^= x >> 33;
        return static_cast<std::size_t>(x);
    }
};

// Generational handle table mapping Handle<Tag> -> T in O(1) with slot reuse.
template <typename Tag, typename T>
class HandleTable {
  public:
    using HandleType = Handle<Tag>;

    template <typename... Args>
    HandleType emplace(Args &&...args) {
        if (!free_.empty()) {
            const std::uint32_t idx = free_.back();
            free_.pop_back();
            Slot &s = slots_[idx];
            s.alive = true;
            s.value = T(std::forward<Args>(args)...);
            ++live_;
            return {idx, s.generation};
        }
        const std::uint32_t idx = static_cast<std::uint32_t>(slots_.size());
        slots_.push_back(Slot{T(std::forward<Args>(args)...), 1u, true});
        ++live_;
        return {idx, 1u};
    }

    bool erase(HandleType h) noexcept {
        if (!alive(h))
            return false;
        Slot &s = slots_[h.index];
        s.alive = false;
        ++s.generation;
        if (s.generation == 0)
            ++s.generation;
        s.value = T{};
        free_.push_back(h.index);
        --live_;
        return true;
    }

    bool alive(HandleType h) const noexcept {
        return h.valid() && h.index < slots_.size() && slots_[h.index].alive &&
               slots_[h.index].generation == h.generation;
    }

    T *get(HandleType h) noexcept { return alive(h) ? &slots_[h.index].value : nullptr; }
    const T *get(HandleType h) const noexcept { return alive(h) ? &slots_[h.index].value : nullptr; }

    std::size_t size() const noexcept { return live_; }
    void clear() noexcept {
        slots_.clear();
        free_.clear();
        live_ = 0;
    }

  private:
    struct Slot {
        T value{};
        std::uint32_t generation{1};
        bool alive{false};
    };
    std::vector<Slot> slots_;
    std::vector<std::uint32_t> free_;
    std::size_t live_{0};
};

} // namespace butter::core
