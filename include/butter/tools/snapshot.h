#pragma once

#include "butter/core/serialization.h"
#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <algorithm>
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
    static constexpr std::uint32_t kFormatVersion = 2u;

    SnapshotKind kind{SnapshotKind::Simulation};
    std::uint64_t tick{0};
    std::uint64_t checksum{0};
    std::vector<std::uint8_t> payload;

    bool empty() const noexcept { return payload.empty(); }
    std::size_t byte_size() const noexcept { return payload.size(); }

    bool verify_checksum() const noexcept {
        if (payload.empty())
            return false;
        core::StateHasher h;
        h.mix_bytes(payload);
        return h.value() == checksum;
    }
};

// Deterministic 64-bit state hash for physics2d::World (Level 1 / Level 2 determinism checks).
inline std::uint64_t compute_state_hash(const physics2d::World &world) noexcept {
    core::StateHasher h;
    h.mix_u32(static_cast<std::uint32_t>(world.body_count()));
    h.mix_u32(static_cast<std::uint32_t>(world.joint_count()));
    h.mix_f64(world.simulation_time());
    world.for_each_body([&](const physics2d::Body &b) {
        const auto bid = world.id(b);
        h.mix_u32(bid.index);
        h.mix_u64(bid.generation);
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
    h.mix_u32(static_cast<std::uint32_t>(world.joint_count()));
    h.mix_f64(world.simulation_time());
    world.for_each_body([&](const physics3d::Body &b) {
        const auto bid = world.id(b);
        h.mix_u32(bid.index);
        h.mix_u64(bid.generation);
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
    w.reserve(64 + world.body_count() * 72 + world.joint_count() * 64);
    w.write_u32(WorldSnapshot::kMagic2D);
    w.write_u32(WorldSnapshot::kFormatVersion);
    w.write_u8(static_cast<std::uint8_t>(kind));
    w.write_f64(world.simulation_time());
    w.write_f32(world.config().gravity.x);
    w.write_f32(world.config().gravity.y);
    w.write_u32(static_cast<std::uint32_t>(world.body_count()));
    world.for_each_body([&](const physics2d::Body &b) {
        const auto bid = world.id(b);
        w.write_u32(bid.index);
        w.write_u64(bid.generation);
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
    if (kind != SnapshotKind::Transform) {
        w.write_u32(static_cast<std::uint32_t>(world.joint_count()));
        world.for_each_joint([&](const physics2d::DistanceJoint &j) {
            const auto ida = j.a ? world.id(*j.a) : physics2d::World::BodyId{};
            const auto idb = j.b ? world.id(*j.b) : physics2d::World::BodyId{};
            w.write_u32(ida.index);
            w.write_u64(ida.generation);
            w.write_u32(idb.index);
            w.write_u64(idb.generation);
            w.write_u8(static_cast<std::uint8_t>(j.kind));
            w.write_bool(j.broken);
            w.write_f32(j.damage);
            float state[8]{};
            const std::uint8_t n = j.save_solver_state(state);
            w.write_u8(n);
            for (std::uint8_t k = 0; k < n; ++k)
                w.write_f32(state[k]);
        });
        const auto contacts = world.export_cached_contacts_for_snapshot();
        w.write_u32(static_cast<std::uint32_t>(contacts.size()));
        for (const auto &c : contacts) {
            w.write_u32(c.id_a);
            w.write_u64(c.gen_a);
            w.write_u32(c.fixture_a);
            w.write_u32(c.id_b);
            w.write_u64(c.gen_b);
            w.write_u32(c.fixture_b);
            w.write_f32(c.dt);
            w.write_f32(c.normal.x);
            w.write_f32(c.normal.y);
            w.write_f32(c.local_normal.x);
            w.write_f32(c.local_normal.y);
            w.write_f32(c.friction);
            w.write_u8(c.count);
            for (std::uint8_t k = 0; k < c.count; ++k) {
                w.write_f32(c.points[k].local_a.x);
                w.write_f32(c.points[k].local_a.y);
                w.write_f32(c.points[k].local_b.x);
                w.write_f32(c.points[k].local_b.y);
                w.write_f32(c.points[k].normal_impulse);
                w.write_f32(c.points[k].tangent_impulse);
                w.write_f32(c.points[k].target);
                w.write_u32(c.points[k].feature);
            }
        }
    }
    WorldSnapshot snap{};
    snap.kind = kind;
    snap.tick = tick;
    snap.payload = w.take();
    core::StateHasher h;
    h.mix_bytes(snap.payload);
    snap.checksum = h.value();
    return snap;
}

// Atomic / transactional restore: validates checksum, format, and full body/joint/contact
// identity+generation bijection BEFORE mutating any world state. On failure, throws and
// leaves `world` completely unchanged.
inline void restore_state(physics2d::World &world, const WorldSnapshot &snapshot) {
    if (!snapshot.verify_checksum())
        throw std::runtime_error("2D WorldSnapshot checksum verification failed");
    core::BinaryReader r(snapshot.payload);
    if (r.read_u32() != WorldSnapshot::kMagic2D || r.read_u32() != WorldSnapshot::kFormatVersion)
        throw std::runtime_error("Invalid 2D WorldSnapshot header");
    const std::uint8_t raw_kind = r.read_u8();
    if (raw_kind > static_cast<std::uint8_t>(SnapshotKind::Rollback))
        throw std::runtime_error("Invalid 2D WorldSnapshot kind");
    const auto kind = static_cast<SnapshotKind>(raw_kind);
    const double sim_time = r.read_f64();
    const float gx = r.read_f32();
    const float gy = r.read_f32();
    const std::uint32_t count = r.read_u32();
    if (count != world.body_count())
        throw std::runtime_error("2D WorldSnapshot body count mismatch");

    struct BodyRecord {
        physics2d::Body *target{};
        physics2d::BodyType type{};
        float px{}, py{}, angle{};
        float vx{}, vy{}, av{};
        float fx{}, fy{}, torque{};
        bool sleeping{};
        std::int32_t sleep_counter{};
    };
    std::vector<BodyRecord> bodies;
    bodies.reserve(count);
    std::vector<std::uint8_t> seen(world.identity_capacity(), 0u);
    for (std::uint32_t i = 0; i < count; ++i) {
        const std::uint32_t idx = r.read_u32();
        const std::uint64_t gen = r.read_u64();
        physics2d::Body *target = world.body_by_identity(idx, gen);
        if (!target || idx >= seen.size() || seen[idx])
            throw std::runtime_error("2D WorldSnapshot body identity/generation mismatch");
        seen[idx] = 1u;
        BodyRecord rec{};
        rec.target = target;
        rec.type = static_cast<physics2d::BodyType>(r.read_u8());
        rec.px = r.read_f32();
        rec.py = r.read_f32();
        rec.angle = r.read_f32();
        if (kind != SnapshotKind::Transform) {
            rec.vx = r.read_f32();
            rec.vy = r.read_f32();
            rec.av = r.read_f32();
            rec.fx = r.read_f32();
            rec.fy = r.read_f32();
            rec.torque = r.read_f32();
            rec.sleeping = r.read_bool();
            rec.sleep_counter = r.read_i32();
        }
        bodies.push_back(rec);
    }

    struct JointRecord {
        physics2d::DistanceJoint *target{};
        bool broken{};
        float damage{};
        std::uint8_t state_count{};
        float state[8]{};
    };
    std::vector<JointRecord> joints;
    std::vector<physics2d::World::SnapshotCachedContact> contacts;
    if (kind != SnapshotKind::Transform) {
        const std::uint32_t jcount = r.read_u32();
        if (jcount != world.joint_count())
            throw std::runtime_error("2D WorldSnapshot joint count mismatch");
        std::vector<physics2d::DistanceJoint *> live_joints;
        live_joints.reserve(jcount);
        world.for_each_joint([&](physics2d::DistanceJoint &j) { live_joints.push_back(&j); });
        joints.reserve(jcount);
        for (std::uint32_t i = 0; i < jcount; ++i) {
            const std::uint32_t id_a = r.read_u32();
            const std::uint64_t gen_a = r.read_u64();
            const std::uint32_t id_b = r.read_u32();
            const std::uint64_t gen_b = r.read_u64();
            const auto jkind = static_cast<physics2d::JointKind>(r.read_u8());
            auto *j = live_joints[i];
            const auto cur_a = j->a ? world.id(*j->a) : physics2d::World::BodyId{};
            const auto cur_b = j->b ? world.id(*j->b) : physics2d::World::BodyId{};
            if (j->kind != jkind || cur_a.index != id_a || cur_a.generation != gen_a ||
                cur_b.index != id_b || cur_b.generation != gen_b)
                throw std::runtime_error("2D WorldSnapshot joint topology mismatch");
            JointRecord jr{};
            jr.target = j;
            jr.broken = r.read_bool();
            jr.damage = r.read_f32();
            jr.state_count = r.read_u8();
            if (jr.state_count > 8)
                throw std::runtime_error("2D WorldSnapshot invalid joint state size");
            for (std::uint8_t k = 0; k < jr.state_count; ++k)
                jr.state[k] = r.read_f32();
            joints.push_back(jr);
        }

        const std::uint32_t ccount = r.read_u32();
        contacts.reserve(ccount);
        for (std::uint32_t i = 0; i < ccount; ++i) {
            physics2d::World::SnapshotCachedContact sc{};
            sc.id_a = r.read_u32();
            sc.gen_a = r.read_u64();
            sc.fixture_a = r.read_u32();
            sc.id_b = r.read_u32();
            sc.gen_b = r.read_u64();
            sc.fixture_b = r.read_u32();
            sc.dt = r.read_f32();
            sc.normal.x = r.read_f32();
            sc.normal.y = r.read_f32();
            sc.local_normal.x = r.read_f32();
            sc.local_normal.y = r.read_f32();
            sc.friction = r.read_f32();
            sc.count = r.read_u8();
            if (sc.count == 0 || sc.count > 2)
                throw std::runtime_error("2D WorldSnapshot invalid contact point count");
            const physics2d::Body *ba = world.body_by_identity(sc.id_a, sc.gen_a);
            const physics2d::Body *bb = world.body_by_identity(sc.id_b, sc.gen_b);
            if (!ba || !bb)
                throw std::runtime_error("2D WorldSnapshot contact body mismatch");
            if ((sc.fixture_a != 0xffffffffu && sc.fixture_a >= ba->fixtures.size()) ||
                (sc.fixture_b != 0xffffffffu && sc.fixture_b >= bb->fixtures.size()))
                throw std::runtime_error("2D WorldSnapshot contact fixture mismatch");
            for (std::uint8_t k = 0; k < sc.count; ++k) {
                sc.points[k].local_a.x = r.read_f32();
                sc.points[k].local_a.y = r.read_f32();
                sc.points[k].local_b.x = r.read_f32();
                sc.points[k].local_b.y = r.read_f32();
                sc.points[k].normal_impulse = r.read_f32();
                sc.points[k].tangent_impulse = r.read_f32();
                sc.points[k].target = r.read_f32();
                sc.points[k].feature = r.read_u32();
            }
            contacts.push_back(sc);
        }
    }
    if (r.remaining() != 0)
        throw std::runtime_error("2D WorldSnapshot trailing bytes");

    // Validation succeeded: commit atomically.
    world.set_simulation_time(sim_time);
    world.mutable_config().gravity = {gx, gy};
    for (const auto &rec : bodies) {
        auto &b = *rec.target;
        b.type = rec.type;
        b.transform.position = {rec.px, rec.py};
        b.transform.angle = rec.angle;
        if (kind != SnapshotKind::Transform) {
            b.velocity = {rec.vx, rec.vy};
            b.angular_velocity = rec.av;
            b.force = {rec.fx, rec.fy};
            b.torque = rec.torque;
            b.sleeping = rec.sleeping;
            b.sleep_counter = rec.sleep_counter;
        }
        b.note_mutated();
    }
    for (const auto &jr : joints) {
        jr.target->broken = jr.broken;
        jr.target->damage = jr.damage;
        jr.target->load_solver_state(jr.state, jr.state_count);
    }
    world.invalidate_cached_contacts_for_restore();
    if (kind != SnapshotKind::Transform && !contacts.empty())
        world.import_cached_contacts_for_snapshot(contacts);
    world.sync_edit_baseline_after_restore();
}

inline bool try_restore_state(physics2d::World &world, const WorldSnapshot &snapshot) noexcept {
    try {
        restore_state(world, snapshot);
        return true;
    } catch (...) {
        return false;
    }
}

// Pointer-free little-endian binary snapshot for physics3d::World.
inline WorldSnapshot save_state(const physics3d::World &world,
                                SnapshotKind kind = SnapshotKind::Simulation,
                                std::uint64_t tick = 0) {
    core::BinaryWriter w;
    w.reserve(64 + world.body_count() * 104 + world.joint_count() * 80);
    w.write_u32(WorldSnapshot::kMagic3D);
    w.write_u32(WorldSnapshot::kFormatVersion);
    w.write_u8(static_cast<std::uint8_t>(kind));
    w.write_f64(world.simulation_time());
    w.write_f32(world.config().gravity.x);
    w.write_f32(world.config().gravity.y);
    w.write_f32(world.config().gravity.z);
    w.write_u32(static_cast<std::uint32_t>(world.body_count()));
    world.for_each_body([&](const physics3d::Body &b) {
        const auto bid = world.id(b);
        w.write_u32(bid.index);
        w.write_u64(bid.generation);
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
    if (kind != SnapshotKind::Transform) {
        w.write_u32(static_cast<std::uint32_t>(world.joint_count()));
        world.for_each_joint([&](const physics3d::DistanceJoint &j) {
            const auto ida = j.a ? world.id(*j.a) : physics3d::World::BodyId{};
            const auto idb = j.b ? world.id(*j.b) : physics3d::World::BodyId{};
            w.write_u32(ida.index);
            w.write_u64(ida.generation);
            w.write_u32(idb.index);
            w.write_u64(idb.generation);
            w.write_u8(static_cast<std::uint8_t>(j.kind()));
            w.write_bool(j.enabled);
            w.write_bool(j.broken);
            w.write_f32(j.damage);
            float state[12]{};
            const std::uint8_t n = j.save_solver_state(state);
            w.write_u8(n);
            for (std::uint8_t k = 0; k < n; ++k)
                w.write_f32(state[k]);
        });
        const auto contacts = world.export_cached_contacts_for_snapshot();
        w.write_u32(static_cast<std::uint32_t>(contacts.size()));
        for (const auto &c : contacts) {
            w.write_u32(c.id_a);
            w.write_u64(c.gen_a);
            w.write_u32(c.fixture_a);
            w.write_u32(c.id_b);
            w.write_u64(c.gen_b);
            w.write_u32(c.fixture_b);
            w.write_f32(c.impulse_dt);
            w.write_f32(c.normal.x);
            w.write_f32(c.normal.y);
            w.write_f32(c.normal.z);
            w.write_f32(c.tangent1.x);
            w.write_f32(c.tangent1.y);
            w.write_f32(c.tangent1.z);
            w.write_f32(c.tangent2.x);
            w.write_f32(c.tangent2.y);
            w.write_f32(c.tangent2.z);
            w.write_u8(c.count);
            for (std::uint8_t k = 0; k < c.count; ++k) {
                w.write_f32(c.points[k].position.x);
                w.write_f32(c.points[k].position.y);
                w.write_f32(c.points[k].position.z);
                w.write_f32(c.points[k].local_a.x);
                w.write_f32(c.points[k].local_a.y);
                w.write_f32(c.points[k].local_a.z);
                w.write_f32(c.points[k].local_b.x);
                w.write_f32(c.points[k].local_b.y);
                w.write_f32(c.points[k].local_b.z);
                w.write_u32(c.points[k].feature_id);
                w.write_f32(c.points[k].normal_impulse);
                w.write_f32(c.points[k].t1_impulse);
                w.write_f32(c.points[k].t2_impulse);
            }
        }
    }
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
    if (!snapshot.verify_checksum())
        throw std::runtime_error("3D WorldSnapshot checksum verification failed");
    core::BinaryReader r(snapshot.payload);
    if (r.read_u32() != WorldSnapshot::kMagic3D || r.read_u32() != WorldSnapshot::kFormatVersion)
        throw std::runtime_error("Invalid 3D WorldSnapshot header");
    const std::uint8_t raw_kind = r.read_u8();
    if (raw_kind > static_cast<std::uint8_t>(SnapshotKind::Rollback))
        throw std::runtime_error("Invalid 3D WorldSnapshot kind");
    const auto kind = static_cast<SnapshotKind>(raw_kind);
    const double sim_time = r.read_f64();
    const float gx = r.read_f32();
    const float gy = r.read_f32();
    const float gz = r.read_f32();
    const std::uint32_t count = r.read_u32();
    if (count != world.body_count())
        throw std::runtime_error("3D WorldSnapshot body count mismatch");

    struct BodyRecord {
        physics3d::Body *target{};
        physics3d::BodyType type{};
        float px{}, py{}, pz{};
        float rw{}, rx{}, ry{}, rz{};
        float vx{}, vy{}, vz{};
        float avx{}, avy{}, avz{};
        float fx{}, fy{}, fz{};
        float tx{}, ty{}, tz{};
        bool sleeping{};
        std::int32_t sleep_counter{};
    };
    std::vector<BodyRecord> bodies;
    bodies.reserve(count);
    std::vector<std::uint8_t> seen(world.identity_capacity(), 0u);
    for (std::uint32_t i = 0; i < count; ++i) {
        const std::uint32_t idx = r.read_u32();
        const std::uint64_t gen = r.read_u64();
        physics3d::Body *target = world.body_by_identity(idx, gen);
        if (!target || idx >= seen.size() || seen[idx])
            throw std::runtime_error("3D WorldSnapshot body identity/generation mismatch");
        seen[idx] = 1u;
        BodyRecord rec{};
        rec.target = target;
        rec.type = static_cast<physics3d::BodyType>(r.read_u8());
        rec.px = r.read_f32();
        rec.py = r.read_f32();
        rec.pz = r.read_f32();
        rec.rw = r.read_f32();
        rec.rx = r.read_f32();
        rec.ry = r.read_f32();
        rec.rz = r.read_f32();
        if (kind != SnapshotKind::Transform) {
            rec.vx = r.read_f32();
            rec.vy = r.read_f32();
            rec.vz = r.read_f32();
            rec.avx = r.read_f32();
            rec.avy = r.read_f32();
            rec.avz = r.read_f32();
            rec.fx = r.read_f32();
            rec.fy = r.read_f32();
            rec.fz = r.read_f32();
            rec.tx = r.read_f32();
            rec.ty = r.read_f32();
            rec.tz = r.read_f32();
            rec.sleeping = r.read_bool();
            rec.sleep_counter = r.read_i32();
        }
        bodies.push_back(rec);
    }

    struct JointRecord {
        physics3d::DistanceJoint *target{};
        bool enabled{};
        bool broken{};
        float damage{};
        std::uint8_t state_count{};
        float state[12]{};
    };
    std::vector<JointRecord> joints;
    std::vector<physics3d::World::SnapshotCachedContact> contacts;
    if (kind != SnapshotKind::Transform) {
        const std::uint32_t jcount = r.read_u32();
        if (jcount != world.joint_count())
            throw std::runtime_error("3D WorldSnapshot joint count mismatch");
        std::vector<physics3d::DistanceJoint *> live_joints;
        live_joints.reserve(jcount);
        world.for_each_joint([&](physics3d::DistanceJoint &j) { live_joints.push_back(&j); });
        joints.reserve(jcount);
        for (std::uint32_t i = 0; i < jcount; ++i) {
            const std::uint32_t id_a = r.read_u32();
            const std::uint64_t gen_a = r.read_u64();
            const std::uint32_t id_b = r.read_u32();
            const std::uint64_t gen_b = r.read_u64();
            const auto jkind = static_cast<physics3d::JointKind>(r.read_u8());
            auto *j = live_joints[i];
            const auto cur_a = j->a ? world.id(*j->a) : physics3d::World::BodyId{};
            const auto cur_b = j->b ? world.id(*j->b) : physics3d::World::BodyId{};
            if (j->kind() != jkind || cur_a.index != id_a || cur_a.generation != gen_a ||
                cur_b.index != id_b || cur_b.generation != gen_b)
                throw std::runtime_error("3D WorldSnapshot joint topology mismatch");
            JointRecord jr{};
            jr.target = j;
            jr.enabled = r.read_bool();
            jr.broken = r.read_bool();
            jr.damage = r.read_f32();
            jr.state_count = r.read_u8();
            if (jr.state_count > 12)
                throw std::runtime_error("3D WorldSnapshot invalid joint state size");
            for (std::uint8_t k = 0; k < jr.state_count; ++k)
                jr.state[k] = r.read_f32();
            joints.push_back(jr);
        }

        const std::uint32_t ccount = r.read_u32();
        contacts.reserve(ccount);
        for (std::uint32_t i = 0; i < ccount; ++i) {
            physics3d::World::SnapshotCachedContact sc{};
            sc.id_a = r.read_u32();
            sc.gen_a = r.read_u64();
            sc.fixture_a = r.read_u32();
            sc.id_b = r.read_u32();
            sc.gen_b = r.read_u64();
            sc.fixture_b = r.read_u32();
            sc.impulse_dt = r.read_f32();
            sc.normal = {r.read_f32(), r.read_f32(), r.read_f32()};
            sc.tangent1 = {r.read_f32(), r.read_f32(), r.read_f32()};
            sc.tangent2 = {r.read_f32(), r.read_f32(), r.read_f32()};
            sc.count = r.read_u8();
            if (sc.count == 0 || sc.count > 4)
                throw std::runtime_error("3D WorldSnapshot invalid contact point count");
            const physics3d::Body *ba = world.body_by_identity(sc.id_a, sc.gen_a);
            const physics3d::Body *bb = world.body_by_identity(sc.id_b, sc.gen_b);
            if (!ba || !bb)
                throw std::runtime_error("3D WorldSnapshot contact body mismatch");
            if ((sc.fixture_a != 0xffffffffu && sc.fixture_a >= ba->fixtures.size()) ||
                (sc.fixture_b != 0xffffffffu && sc.fixture_b >= bb->fixtures.size()))
                throw std::runtime_error("3D WorldSnapshot contact fixture mismatch");
            for (std::uint8_t k = 0; k < sc.count; ++k) {
                sc.points[k].position = {r.read_f32(), r.read_f32(), r.read_f32()};
                sc.points[k].local_a = {r.read_f32(), r.read_f32(), r.read_f32()};
                sc.points[k].local_b = {r.read_f32(), r.read_f32(), r.read_f32()};
                sc.points[k].feature_id = r.read_u32();
                sc.points[k].normal_impulse = r.read_f32();
                sc.points[k].t1_impulse = r.read_f32();
                sc.points[k].t2_impulse = r.read_f32();
            }
            contacts.push_back(sc);
        }
    }
    if (r.remaining() != 0)
        throw std::runtime_error("3D WorldSnapshot trailing bytes");

    // Validation succeeded: commit atomically.
    world.set_simulation_time(sim_time);
    world.mutable_config().gravity = {gx, gy, gz};
    for (const auto &rec : bodies) {
        auto &b = *rec.target;
        b.type = rec.type;
        b.transform.position = {rec.px, rec.py, rec.pz};
        b.transform.rotation = {rec.rw, rec.rx, rec.ry, rec.rz};
        if (kind != SnapshotKind::Transform) {
            b.velocity = {rec.vx, rec.vy, rec.vz};
            b.angular_velocity = {rec.avx, rec.avy, rec.avz};
            b.force = {rec.fx, rec.fy, rec.fz};
            b.torque = {rec.tx, rec.ty, rec.tz};
            b.sleeping = rec.sleeping;
            b.sleep_counter = rec.sleep_counter;
        }
        b.note_mutated();
    }
    for (const auto &jr : joints) {
        jr.target->enabled = jr.enabled;
        jr.target->broken = jr.broken;
        jr.target->damage = jr.damage;
        jr.target->load_solver_state(jr.state, jr.state_count);
    }
    world.invalidate_cached_contacts_for_restore();
    if (kind != SnapshotKind::Transform && !contacts.empty())
        world.import_cached_contacts_for_snapshot(contacts);
    world.sync_edit_baseline_after_restore();
}

inline bool try_restore_state(physics3d::World &world, const WorldSnapshot &snapshot) noexcept {
    try {
        restore_state(world, snapshot);
        return true;
    } catch (...) {
        return false;
    }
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
