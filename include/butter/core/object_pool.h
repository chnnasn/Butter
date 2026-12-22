#pragma once

#include "butter/core/allocator.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <new>
#include <utility>
#include <vector>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
#include <xmmintrin.h>
#endif

namespace butter::core {

inline void prefetch_read(const void *ptr) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(ptr, 0, 1);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
    _mm_prefetch(static_cast<const char *>(ptr), _MM_HINT_T0);
#else
    (void)ptr;
#endif
}

// Chunked O(1) pool allocator with pointer stability and full slot reuse.
template <typename T>
class ObjectPool {
  public:
    explicit ObjectPool(std::size_t block_capacity = 256,
                        Allocator *allocator = &DefaultAllocator::instance())
        : block_capacity_(std::max<std::size_t>(1, block_capacity)),
          allocator_(allocator ? allocator : &DefaultAllocator::instance()) {}

    ObjectPool(const ObjectPool &) = delete;
    ObjectPool &operator=(const ObjectPool &) = delete;

    ~ObjectPool() { release_all(); }

    template <typename... Args>
    T *create(Args &&...args) {
        if (!free_head_)
            allocate_block();
        Slot *slot = free_head_;
        free_head_ = slot->next;
        ++live_count_;
        return ::new (static_cast<void *>(&slot->storage)) T(std::forward<Args>(args)...);
    }

    void destroy(T *ptr) noexcept {
        if (!ptr)
            return;
        ptr->~T();
        auto *slot = reinterpret_cast<Slot *>(ptr);
        slot->next = free_head_;
        free_head_ = slot;
        --live_count_;
    }

    std::size_t live_count() const noexcept { return live_count_; }
    std::size_t capacity() const noexcept { return blocks_.size() * block_capacity_; }
    std::size_t block_count() const noexcept { return blocks_.size(); }

    void reserve(std::size_t count) {
        while (capacity() < count)
            allocate_block();
    }

  private:
    union alignas(alignof(T) > alignof(void *) ? alignof(T) : alignof(void *)) Slot {
        alignas(T) std::byte storage[sizeof(T)];
        Slot *next;
    };

    void allocate_block() {
        const std::size_t bytes = block_capacity_ * sizeof(Slot);
        auto *raw = static_cast<Slot *>(allocator_->allocate(bytes, alignof(Slot)));
        blocks_.push_back(raw);
        for (std::size_t i = block_capacity_; i-- > 0;) {
            raw[i].next = free_head_;
            free_head_ = &raw[i];
        }
    }

    void release_all() noexcept {
        const std::size_t bytes = block_capacity_ * sizeof(Slot);
        for (Slot *block : blocks_)
            allocator_->deallocate(block, bytes, alignof(Slot));
        blocks_.clear();
        free_head_ = nullptr;
        live_count_ = 0;
    }

    std::size_t block_capacity_{256};
    Allocator *allocator_{&DefaultAllocator::instance()};
    std::vector<Slot *> blocks_;
    Slot *free_head_{nullptr};
    std::size_t live_count_{0};
};

} // namespace butter::core
