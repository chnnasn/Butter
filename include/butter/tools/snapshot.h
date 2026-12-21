#pragma once

#include "butter/core/serialization.h"
#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace butter::tools {

enum class SnapshotKind : std::uint8_t {
    Transform = 0,  // Editor preview / light save
    Simulation = 1, // Complete simulation recovery
    Rollback = 2    // High-frequency network rollback
};

struct WorldSnapshot {
    static constexpr std::uint32_t kMagic2D = 0x32425442u; // "BTB2"
    static constexpr std::uint32_t kMagic3D = 0x33425442u; // "BTB3"
    static constexpr std::uint32_t kFormatVersion = 1u;

    SnapshotKind kind{SnapshotKind::Simulation};
    std::uint64_t tick{0};
    std::uint64_t checksum{0};
    std::vector<std::uint8_t> payload;

    bool empty() const noexcept { return payload.empty(); }
    std::size_t byte_size() const noexcept { return payload.size(); }
};

// Deterministic 64-bit state hash for physics2d::World (Level 1 / Level 2 determinism checks).
inline std::uint64_t compute_state_hash(const physics2d::World &world) noexcept {
    core::StateHasher h;
    h.mix_u32(static_cast<std::uint32_t>(world.body_count()));
    h.mix_f64(world.simulation_time());
    world.for_each_body([&](const physics2d::Body &b) {
        h.mix_u32(b.identity_slot);
        h.mix_u8(static_cast<std::uint8_t>(b.type));
        h.mix_f32(b.transform.position.x);
        h.mix_f32(b.transform.position.y);
        h.mix_f32(b.transform.angle);
        h.mix_f32(b.velocity.x);
        h.mix_f32(b.velocity.y);
        h.mix_f32(b.angular_velocity);
        h.mix_u8(b.sleeping ? 1u : 0u);
        h.mix_u32(static_cast<std::uint32_t>(b.sleep_counter));
    });
    return h.value();
}

// Deterministic 64-bit state hash for physics3d::World.
inline std::uint64_t compute_state_hash(const physics3d::World &world) noexcept {
    core::StateHasher h;
    h.mix_u32(static_cast<std::uint32_t>(world.body_count()));
    h.mix_f64(world.simulation_time());
    world.for_each_body([&](const physics3d::Body &b) {
        h.mix_u32(b.identity_slot);
        h.mix_u8(static_cast<std::uint8_t>(b.type));
        h.mix_f32(b.transform.position.x);
        h.mix_f32(b.transform.position.y);
        h.mix_f32(b.transform.position.z);
        h.mix_f32(b.transform.rotation.w);
        h.mix_f32(b.transform.rotation.x);
        h.mix_f32(b.transform.rotation.y);
        h.mix_f32(b.transform.rotation.z);
        h.mix_f32(b.velocity.x);
        h.mix_f32(b.velocity.y);
        h.mix_f32(b.velocity.z);
        h.mix_f32(b.angular_velocity.x);
        h.mix_f32(b.angular_velocity.y);
        h.mix_f32(b.angular_velocity.z);
        h.mix_u8(b.sleeping ? 1u : 0u);
        h.mix_u32(static_cast<std::uint32_t>(b.sleep_counter));
    });
    return h.value();
}

// Pointer-free little-endian binary snapshot for physics2d::World.
inline WorldSnapshot save_state(const physics2d::World &world,
                                SnapshotKind kind = SnapshotKind::Simulation,
                                std::uint64_t tick = 0) {
    core::BinaryWriter w;
    w.reserve(64 + world.body_count() * 64);
    w.write_u32(WorldSnapshot::kMagic2D);
    w.write_u32(WorldSnapshot::kFormatVersion);
    w.write_u8(static_cast<std::uint8_t>(kind));
    w.write_f64(world.simulation_time());
    w.write_f32(world.config().gravity.x);
    w.write_f32(world.config().gravity.y);
    w.write_u32(static_cast<std::uint32_t>(world.body_count()));
    world.for_each_body([&](const physics2d::Body &b) {
        w.write_u32(b.identity_slot);
        w.write_u8(static_cast<std::uint8_t>(b.type));
        w.write_f32(b.transform.position.x);
        w.write_f32(b.transform.position.y);
        w.write_f32(b.transform.angle);
        if (kind != SnapshotKind::Transform) {
            w.write_f32(b.velocity.x);
            w.write_f32(b.velocity.y);
            w.write_f32(b.angular_velocity);
            w.write_f32(b.force.x);
            w.write_f32(b.force.y);
            w.write_f32(b.torque);
            w.write_bool(b.sleeping);
            w.write_i32(b.sleep_counter);
        }
    });
    WorldSnapshot snap{};
    snap.kind = kind;
    snap.tick = tick;
    snap.payload = w.take();
    core::StateHasher h;
    h.mix_bytes(snap.payload);
    snap.checksum = h.value();
    return snap;
}

inline void restore_state(physics2d::World &world, const WorldSnapshot &snapshot) {
    core::BinaryReader r(snapshot.payload);
    if (r.read_u32() != WorldSnapshot::kMagic2D || r.read_u32() != WorldSnapshot::kFormatVersion)
        throw std::runtime_error("Invalid 2D WorldSnapshot header");
    const auto kind = static_cast<SnapshotKind>(r.read_u8());
    world.set_simulation_time(r.read_f64());
    world.mutable_config().gravity.x = r.read_f32();
    world.mutable_config().gravity.y = r.read_f32();
    const std::uint32_t count = r.read_u32();
    if (count != world.body_count())
        throw std::runtime_error("2D WorldSnapshot body count mismatch");
    world.for_each_body([&](physics2d::Body &b) {
        (void)r.read_u32(); // stable identity slot
        b.type = static_cast<physics2d::BodyType>(r.read_u8());
        b.transform.position.x = r.read_f32();
        b.transform.position.y = r.read_f32();
        b.transform.angle = r.read_f32();
        if (kind != SnapshotKind::Transform) {
            b.velocity.x = r.read_f32();
            b.velocity.y = r.read_f32();
            b.angular_velocity = r.read_f32();
            b.force.x = r.read_f32();
            b.force.y = r.read_f32();
            b.torque = r.read_f32();
            b.sleeping = r.read_bool();
            b.sleep_counter = r.read_i32();
        }
        b.note_mutated();
    });
    world.invalidate_cached_contacts_for_restore();
}

// Pointer-free little-endian binary snapshot for physics3d::World.
inline WorldSnapshot save_state(const physics3d::World &world,
                                SnapshotKind kind = SnapshotKind::Simulation,
                                std::uint64_t tick = 0) {
    core::BinaryWriter w;
    w.reserve(64 + world.body_count() * 96);
    w.write_u32(WorldSnapshot::kMagic3D);
    w.write_u32(WorldSnapshot::kFormatVersion);
    w.write_u8(static_cast<std::uint8_t>(kind));
    w.write_f64(world.simulation_time());
    w.write_f32(world.config().gravity.x);
    w.write_f32(world.config().gravity.y);
    w.write_f32(world.config().gravity.z);
    w.write_u32(static_cast<std::uint32_t>(world.body_count()));
    world.for_each_body([&](const physics3d::Body &b) {
        w.write_u32(b.identity_slot);
        w.write_u8(static_cast<std::uint8_t>(b.type));
        w.write_f32(b.transform.position.x);
        w.write_f32(b.transform.position.y);
        w.write_f32(b.transform.position.z);
        w.write_f32(b.transform.rotation.w);
        w.write_f32(b.transform.rotation.x);
        w.write_f32(b.transform.rotation.y);
        w.write_f32(b.transform.rotation.z);
        if (kind != SnapshotKind::Transform) {
            w.write_f32(b.velocity.x);
            w.write_f32(b.velocity.y);
            w.write_f32(b.velocity.z);
            w.write_f32(b.angular_velocity.x);
            w.write_f32(b.angular_velocity.y);
            w.write_f32(b.angular_velocity.z);
            w.write_f32(b.force.x);
            w.write_f32(b.force.y);
            w.write_f32(b.force.z);
            w.write_f32(b.torque.x);
            w.write_f32(b.torque.y);
            w.write_f32(b.torque.z);
            w.write_bool(b.sleeping);
            w.write_i32(b.sleep_counter);
        }
    });
    WorldSnapshot snap{};
    snap.kind = kind;
    snap.tick = tick;
    snap.payload = w.take();
    core::StateHasher h;
    h.mix_bytes(snap.payload);
    snap.checksum = h.value();
    return snap;
}

inline void restore_state(physics3d::World &world, const WorldSnapshot &snapshot) {
    core::BinaryReader r(snapshot.payload);
    if (r.read_u32() != WorldSnapshot::kMagic3D || r.read_u32() != WorldSnapshot::kFormatVersion)
        throw std::runtime_error("Invalid 3D WorldSnapshot header");
    const auto kind = static_cast<SnapshotKind>(r.read_u8());
    world.set_simulation_time(r.read_f64());
    world.mutable_config().gravity.x = r.read_f32();
    world.mutable_config().gravity.y = r.read_f32();
    world.mutable_config().gravity.z = r.read_f32();
    const std::uint32_t count = r.read_u32();
    if (count != world.body_count())
        throw std::runtime_error("3D WorldSnapshot body count mismatch");
    world.for_each_body([&](physics3d::Body &b) {
        (void)r.read_u32();
        b.type = static_cast<physics3d::BodyType>(r.read_u8());
        b.transform.position.x = r.read_f32();
        b.transform.position.y = r.read_f32();
        b.transform.position.z = r.read_f32();
        b.transform.rotation.w = r.read_f32();
        b.transform.rotation.x = r.read_f32();
        b.transform.rotation.y = r.read_f32();
        b.transform.rotation.z = r.read_f32();
        if (kind != SnapshotKind::Transform) {
            b.velocity.x = r.read_f32();
            b.velocity.y = r.read_f32();
            b.velocity.z = r.read_f32();
            b.angular_velocity.x = r.read_f32();
            b.angular_velocity.y = r.read_f32();
            b.angular_velocity.z = r.read_f32();
            b.force.x = r.read_f32();
            b.force.y = r.read_f32();
            b.force.z = r.read_f32();
            b.torque.x = r.read_f32();
            b.torque.y = r.read_f32();
            b.torque.z = r.read_f32();
            b.sleeping = r.read_bool();
            b.sleep_counter = r.read_i32();
        }
        b.note_mutated();
    });
    world.invalidate_cached_contacts_for_restore();
}

// Ring buffer of rollback snapshots for deterministic networked rollback / resimulation.
class RollbackBuffer {
  public:
    explicit RollbackBuffer(std::size_t capacity = 128)
        : ring_(std::max<std::size_t>(1, capacity)) {}

    void push(WorldSnapshot snap) {
        ring_[snap.tick % ring_.size()] = std::move(snap);
    }

    const WorldSnapshot *find(std::uint64_t tick) const noexcept {
        const auto &slot = ring_[tick % ring_.size()];
        return (!slot.empty() && slot.tick == tick) ? &slot : nullptr;
    }

    std::size_t capacity() const noexcept { return ring_.size(); }

  private:
    std::vector<WorldSnapshot> ring_;
};

} // namespace butter::tools
