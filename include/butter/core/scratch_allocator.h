#pragma once

#include "butter/core/allocator.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <new>
#include <span>
#include <utility>
#include <vector>

namespace butter::core {

// Linear bump-pointer scratch/frame allocator for zero-allocation steady-state steps.
class ScratchAllocator {
  public:
    explicit ScratchAllocator(std::size_t initial_bytes = 256 * 1024,
                              Allocator *allocator = &DefaultAllocator::instance())
        : allocator_(allocator ? allocator : &DefaultAllocator::instance()) {
        if (initial_bytes > 0)
            grow(initial_bytes);
    }

    ScratchAllocator(const ScratchAllocator &) = delete;
    ScratchAllocator &operator=(const ScratchAllocator &) = delete;

    ~ScratchAllocator() {
        if (buffer_)
            allocator_->deallocate(buffer_, capacity_, 64);
        for (const auto &ov : overflow_)
            allocator_->deallocate(ov.ptr, ov.size, ov.align);
    }

    struct Mark {
        std::size_t offset{0};
        std::size_t overflow_count{0};
    };

    Mark mark() const noexcept { return {offset_, overflow_.size()}; }

    void rewind(Mark m) noexcept {
        offset_ = std::min(m.offset, offset_);
        while (overflow_.size() > m.overflow_count) {
            const auto &ov = overflow_.back();
            allocator_->deallocate(ov.ptr, ov.size, ov.align);
            overflow_.pop_back();
        }
    }

    void reset() noexcept {
        if (!overflow_.empty()) {
            const std::size_t needed = std::max(capacity_ * 2, peak_bytes_);
            for (const auto &ov : overflow_)
                allocator_->deallocate(ov.ptr, ov.size, ov.align);
            overflow_.clear();
            grow(needed);
        }
        offset_ = 0;
    }

    void *allocate(std::size_t size, std::size_t alignment = alignof(std::max_align_t)) {
        const std::size_t align = std::max<std::size_t>(alignment, 1);
        const std::size_t aligned = (offset_ + (align - 1)) & ~(align - 1);
        if (buffer_ && aligned + size <= capacity_) {
            void *ptr = buffer_ + aligned;
            offset_ = aligned + size;
            peak_bytes_ = std::max(peak_bytes_, offset_);
            return ptr;
        }
        // Overflow fallback so a burst step never fails; absorbed on next reset().
        void *ptr = allocator_->allocate(size, align);
        overflow_.push_back({ptr, size, align});
        std::size_t total = offset_;
        for (const auto &ov : overflow_)
            total += ov.size;
        peak_bytes_ = std::max(peak_bytes_, total);
        return ptr;
    }

    template <typename T>
    std::span<T> allocate_array(std::size_t count) {
        if (count == 0)
            return {};
        T *p = static_cast<T *>(allocate(count * sizeof(T), alignof(T)));
        for (std::size_t i = 0; i < count; ++i)
            ::new (static_cast<void *>(p + i)) T{};
        return {p, count};
    }

    std::size_t used_bytes() const noexcept { return offset_; }
    std::size_t capacity_bytes() const noexcept { return capacity_; }
    std::size_t peak_bytes() const noexcept { return peak_bytes_; }
    std::size_t overflow_count() const noexcept { return overflow_.size(); }

  private:
    struct Overflow {
        void *ptr{};
        std::size_t size{};
        std::size_t align{};
    };

    void grow(std::size_t new_cap) {
        if (buffer_)
            allocator_->deallocate(buffer_, capacity_, 64);
        buffer_ = static_cast<std::byte *>(allocator_->allocate(new_cap, 64));
        capacity_ = new_cap;
        offset_ = 0;
    }

    Allocator *allocator_{&DefaultAllocator::instance()};
    std::byte *buffer_{nullptr};
    std::size_t capacity_{0};
    std::size_t offset_{0};
    std::size_t peak_bytes_{0};
    std::vector<Overflow> overflow_;
};

using FrameAllocator = ScratchAllocator;

class ScopedScratchMark {
  public:
    explicit ScopedScratchMark(ScratchAllocator &alloc) noexcept : alloc_(alloc), mark_(alloc.mark()) {}
    ~ScopedScratchMark() noexcept { alloc_.rewind(mark_); }
    ScopedScratchMark(const ScopedScratchMark &) = delete;
    ScopedScratchMark &operator=(const ScopedScratchMark &) = delete;

  private:
    ScratchAllocator &alloc_;
    ScratchAllocator::Mark mark_;
};

} // namespace butter::core
