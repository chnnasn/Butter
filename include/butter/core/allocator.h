#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>

namespace butter::core {

enum class MemoryCategory : std::uint8_t {
    Persistent = 0,
    Pool = 1,
    Scratch = 2,
    Frame = 3
};

struct MemoryStats {
    std::size_t live_bytes{0};
    std::size_t peak_bytes{0};
    std::size_t total_allocations{0};
    std::size_t total_deallocations{0};
};

// Unified allocator interface supporting custom engine allocators (e.g. TomCat).
struct Allocator {
    virtual ~Allocator() = default;
    virtual void *allocate(std::size_t size, std::size_t alignment = alignof(std::max_align_t)) = 0;
    virtual void deallocate(void *ptr, std::size_t size, std::size_t alignment = alignof(std::max_align_t)) = 0;
};

class DefaultAllocator final : public Allocator {
  public:
    void *allocate(std::size_t size, std::size_t alignment = alignof(std::max_align_t)) override {
        const std::size_t bytes = size ? size : 1;
        const std::size_t align = std::max(alignment, alignof(void *));
#ifdef _MSC_VER
        void *p = _aligned_malloc(bytes, align);
#else
        void *p = nullptr;
        if (posix_memalign(&p, align, bytes) != 0)
            p = nullptr;
#endif
        if (!p)
            throw std::bad_alloc();
        return p;
    }

    void deallocate(void *ptr, std::size_t, std::size_t) override {
        if (!ptr)
            return;
#ifdef _MSC_VER
        _aligned_free(ptr);
#else
        std::free(ptr);
#endif
    }

    static DefaultAllocator &instance() noexcept {
        static DefaultAllocator alloc;
        return alloc;
    }
};

// Thread-safe tracking decorator around any Allocator for peak/live memory monitoring.
class TrackingAllocator final : public Allocator {
  public:
    explicit TrackingAllocator(Allocator *upstream = &DefaultAllocator::instance()) noexcept
        : upstream_(upstream ? upstream : &DefaultAllocator::instance()) {}

    void *allocate(std::size_t size, std::size_t alignment = alignof(std::max_align_t)) override {
        void *p = upstream_->allocate(size, alignment);
        total_allocs_.fetch_add(1, std::memory_order_relaxed);
        const std::size_t live = live_bytes_.fetch_add(size, std::memory_order_relaxed) + size;
        std::size_t prev_peak = peak_bytes_.load(std::memory_order_relaxed);
        while (live > prev_peak &&
               !peak_bytes_.compare_exchange_weak(prev_peak, live, std::memory_order_relaxed)) {
        }
        return p;
    }

    void deallocate(void *ptr, std::size_t size, std::size_t alignment = alignof(std::max_align_t)) override {
        if (!ptr)
            return;
        total_deallocs_.fetch_add(1, std::memory_order_relaxed);
        live_bytes_.fetch_sub(size, std::memory_order_relaxed);
        upstream_->deallocate(ptr, size, alignment);
    }

    MemoryStats stats() const noexcept {
        return {live_bytes_.load(std::memory_order_relaxed),
                peak_bytes_.load(std::memory_order_relaxed),
                total_allocs_.load(std::memory_order_relaxed),
                total_deallocs_.load(std::memory_order_relaxed)};
    }

    void reset_peak() noexcept {
        peak_bytes_.store(live_bytes_.load(std::memory_order_relaxed), std::memory_order_relaxed);
    }

  private:
    Allocator *upstream_;
    std::atomic<std::size_t> live_bytes_{0};
    std::atomic<std::size_t> peak_bytes_{0};
    std::atomic<std::size_t> total_allocs_{0};
    std::atomic<std::size_t> total_deallocs_{0};
};

} // namespace butter::core
