#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <stdexcept>
#include <vector>

namespace butter::core {

// Deterministic little-endian binary writer (never dumps raw pointers or struct padding).
class BinaryWriter {
  public:
    void clear() noexcept { data_.clear(); }
    void reserve(std::size_t bytes) { data_.reserve(bytes); }
    const std::vector<std::uint8_t> &bytes() const noexcept { return data_; }
    std::vector<std::uint8_t> take() noexcept { return std::move(data_); }

    void write_u8(std::uint8_t v) { data_.push_back(v); }
    void write_bool(bool v) { write_u8(v ? 1u : 0u); }
    void write_u32(std::uint32_t v) {
        data_.push_back(static_cast<std::uint8_t>(v & 0xffu));
        data_.push_back(static_cast<std::uint8_t>((v >> 8) & 0xffu));
        data_.push_back(static_cast<std::uint8_t>((v >> 16) & 0xffu));
        data_.push_back(static_cast<std::uint8_t>((v >> 24) & 0xffu));
    }
    void write_i32(std::int32_t v) { write_u32(std::bit_cast<std::uint32_t>(v)); }
    void write_u64(std::uint64_t v) {
        for (int i = 0; i < 8; ++i)
            data_.push_back(static_cast<std::uint8_t>((v >> (8 * i)) & 0xffu));
    }
    void write_f32(float v) {
        // Canonicalize -0.0f to +0.0f for deterministic serialization and hashing.
        if (v == 0.0f) v = 0.0f;
        write_u32(std::bit_cast<std::uint32_t>(v));
    }
    void write_f64(double v) {
        if (v == 0.0) v = 0.0;
        write_u64(std::bit_cast<std::uint64_t>(v));
    }

  private:
    std::vector<std::uint8_t> data_;
};

class BinaryReader {
  public:
    explicit BinaryReader(std::span<const std::uint8_t> bytes) noexcept : data_(bytes) {}

    std::size_t remaining() const noexcept { return data_.size() - cursor_; }
    bool eof() const noexcept { return cursor_ >= data_.size(); }

    std::uint8_t read_u8() {
        require(1);
        return data_[cursor_++];
    }
    bool read_bool() { return read_u8() != 0; }
    std::uint32_t read_u32() {
        require(4);
        const std::uint32_t v = static_cast<std::uint32_t>(data_[cursor_]) |
                                (static_cast<std::uint32_t>(data_[cursor_ + 1]) << 8) |
                                (static_cast<std::uint32_t>(data_[cursor_ + 2]) << 16) |
                                (static_cast<std::uint32_t>(data_[cursor_ + 3]) << 24);
        cursor_ += 4;
        return v;
    }
    std::int32_t read_i32() { return std::bit_cast<std::int32_t>(read_u32()); }
    std::uint64_t read_u64() {
        require(8);
        std::uint64_t v = 0;
        for (int i = 0; i < 8; ++i)
            v |= static_cast<std::uint64_t>(data_[cursor_ + i]) << (8 * i);
        cursor_ += 8;
        return v;
    }
    float read_f32() { return std::bit_cast<float>(read_u32()); }
    double read_f64() { return std::bit_cast<double>(read_u64()); }

  private:
    void require(std::size_t n) const {
        if (cursor_ + n > data_.size())
            throw std::runtime_error("Butter BinaryReader: unexpected end of snapshot buffer");
    }

    std::span<const std::uint8_t> data_;
    std::size_t cursor_{0};
};

// Deterministic 64-bit FNV-1a state checksum helper for replay/determinism validation.
class StateHasher {
  public:
    void mix_u8(std::uint8_t v) noexcept {
        hash_ ^= v;
        hash_ *= 1099511628211ull;
    }
    void mix_u32(std::uint32_t v) noexcept {
        for (int i = 0; i < 4; ++i)
            mix_u8(static_cast<std::uint8_t>((v >> (8 * i)) & 0xffu));
    }
    void mix_u64(std::uint64_t v) noexcept {
        for (int i = 0; i < 8; ++i)
            mix_u8(static_cast<std::uint8_t>((v >> (8 * i)) & 0xffu));
    }
    void mix_f32(float v) noexcept {
        if (v == 0.0f) v = 0.0f;
        mix_u32(std::bit_cast<std::uint32_t>(v));
    }
    void mix_f64(double v) noexcept {
        if (v == 0.0) v = 0.0;
        mix_u64(std::bit_cast<std::uint64_t>(v));
    }
    void mix_bytes(std::span<const std::uint8_t> bytes) noexcept {
        for (std::uint8_t b : bytes)
            mix_u8(b);
    }
    std::uint64_t value() const noexcept { return hash_; }

  private:
    std::uint64_t hash_{14695981039346656039ull};
};

} // namespace butter::core
