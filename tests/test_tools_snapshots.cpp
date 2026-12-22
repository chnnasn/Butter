#include "butter/butter.h"
#include "butter/tools/debug_draw.h"
#include "butter/tools/diagnostics.h"
#include "butter/tools/recorder.h"
#include "butter/tools/snapshot.h"
#include <cassert>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

using namespace butter;

namespace {

struct CountingDebug2D final : tools::DebugRenderer2D {
    int lines{0}, circles{0}, points{0};
    void draw_line(math::Vec2, math::Vec2, tools::DebugColor) override { ++lines; }
    void draw_circle(math::Vec2, float, tools::DebugColor) override { ++circles; }
    void draw_point(math::Vec2, float, tools::DebugColor) override { ++points; }
};

struct CountingDebug3D final : tools::DebugRenderer3D {
    int lines{0}, spheres{0}, boxes{0}, points{0};
    void draw_line(math::Vec3, math::Vec3, tools::DebugColor) override { ++lines; }
    void draw_sphere(math::Vec3, float, tools::DebugColor) override { ++spheres; }
    void draw_box(math::Vec3, math::Vec3, math::Quat, tools::DebugColor) override { ++boxes; }
    void draw_point(math::Vec3, float, tools::DebugColor) override { ++points; }
};

void case_snapshot_2d_transform() {
    physics2d::World world;
    auto &b = world.create_body().dynamic().at(0, 5).circle(0.5f).build();
    auto snap = tools::save_state(world, tools::SnapshotKind::Transform);
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(b.transform.position.y < 4.5f);
    tools::restore_state(world, snap);
    assert(std::abs(b.transform.position.y - 5.0f) < 1e-6f);
}

void case_snapshot_2d_simulation() {
    physics2d::World world;
    world.create_body().static_body().at(0, -0.5f).box(10, 0.5f).build();
    world.create_body().dynamic().at(0, 2).box(0.5f, 0.5f).build();
    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Simulation);
    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t h1 = tools::compute_state_hash(world);
    tools::restore_state(world, snap);
    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == h1);
}

void case_snapshot_2d_rollback_exact() {
    physics2d::World world;
    world.create_body().static_body().at(0, -0.5f).box(10, 0.5f).build();
    world.create_body().dynamic().at(0, 1.0f).circle(0.4f).build();
    world.create_body().dynamic().at(0.1f, 2.2f).circle(0.4f).build();
    for (int i = 0; i < 15; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Rollback);
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t target = tools::compute_state_hash(world);
    tools::restore_state(world, snap);
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == target);
}

void case_snapshot_2d_lifecycle_mismatch_atomic() {
    physics2d::World world;
    auto &a = world.create_body().dynamic().at(1.0f, 0.0f).circle(0.5f).build();
    auto &b = world.create_body().dynamic().at(2.0f, 0.0f).circle(0.5f).build();
    const auto snap = tools::save_state(world, tools::SnapshotKind::Rollback);

    world.destroy_body(a);
    auto &c = world.create_body().dynamic().at(3.0f, 0.0f).circle(0.5f).build();
    world.set_simulation_time(42.0);
    world.mutable_config().gravity = {1.0f, -2.0f};

    assert(!tools::try_restore_state(world, snap));
    bool threw = false;
    try {
        tools::restore_state(world, snap);
    } catch (const std::runtime_error &) {
        threw = true;
    }
    assert(threw);
    // World state must remain completely untouched on failed restore.
    assert(std::abs(b.transform.position.x - 2.0f) < 1e-6f);
    assert(std::abs(c.transform.position.x - 3.0f) < 1e-6f);
    assert(std::abs(world.simulation_time() - 42.0) < 1e-9);
    assert(std::abs(world.config().gravity.x - 1.0f) < 1e-6f);
}

void case_snapshot_2d_checksum_and_joints_contacts() {
    physics2d::World world;
    auto &ground = world.create_body().static_body().at(0.0f, -0.5f).box(20.0f, 0.5f).build();
    auto &b1 = world.create_body().dynamic().at(0.0f, 0.5f).box(0.5f, 0.5f).build();
    auto &b2 = world.create_body().dynamic().at(0.0f, 1.5f).box(0.5f, 0.5f).build();
    auto &pivot = world.create_body().static_body().at(4.0f, 4.0f).circle(0.2f).build();
    auto &pend = world.create_body().dynamic().at(5.0f, 4.0f).box(0.4f, 0.2f).build();
    world.add_hinge_joint_at(pivot, pend, {4.0f, 4.0f});
    (void)ground;
    (void)b1;
    (void)b2;

    for (int i = 0; i < 25; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Rollback, 25);
    assert(snap.verify_checksum());

    // Corrupted snapshot must fail checksum without mutating world.
    auto bad = snap;
    bad.payload[bad.payload.size() / 2] ^= 0x55u;
    assert(!bad.verify_checksum());
    const uint64_t pre_hash = tools::compute_state_hash(world);
    assert(!tools::try_restore_state(world, bad));
    assert(tools::compute_state_hash(world) == pre_hash);

    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t expected = tools::compute_state_hash(world);

    tools::restore_state(world, snap);
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == expected);
}

void case_snapshot_3d_transform() {
    physics3d::World world;
    auto &b = world.create_body().dynamic().at(0, 5, 0).sphere(0.5f).build();
    auto snap = tools::save_state(world, tools::SnapshotKind::Transform);
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(b.transform.position.y < 4.5f);
    tools::restore_state(world, snap);
    assert(std::abs(b.transform.position.y - 5.0f) < 1e-6f);
}

void case_snapshot_3d_simulation() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    world.create_body().dynamic().at(0, 2, 0).box(0.5f, 0.5f, 0.5f).build();
    for (int i = 0; i < 15; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Simulation);
    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t h1 = tools::compute_state_hash(world);
    tools::restore_state(world, snap);
    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == h1);
}

void case_snapshot_3d_rollback_exact() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    world.create_body().dynamic().at(0, 1.0f, 0).sphere(0.4f).build();
    world.create_body().dynamic().at(0.1f, 2.2f, 0).sphere(0.4f).build();
    for (int i = 0; i < 15; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Rollback);
    for (int i = 0; i < 25; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t target = tools::compute_state_hash(world);
    tools::restore_state(world, snap);
    for (int i = 0; i < 25; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == target);
}

void case_snapshot_3d_lifecycle_mismatch_atomic() {
    physics3d::World world;
    auto &a = world.create_body().dynamic().at(1.0f, 0.0f, 0.0f).sphere(0.5f).build();
    auto &b = world.create_body().dynamic().at(2.0f, 0.0f, 0.0f).sphere(0.5f).build();
    const auto snap = tools::save_state(world, tools::SnapshotKind::Rollback);

    world.destroy_body(a);
    auto &c = world.create_body().dynamic().at(3.0f, 0.0f, 0.0f).sphere(0.5f).build();
    world.set_simulation_time(42.0);
    world.mutable_config().gravity = {1.0f, -2.0f, 3.0f};

    assert(!tools::try_restore_state(world, snap));
    bool threw = false;
    try {
        tools::restore_state(world, snap);
    } catch (const std::runtime_error &) {
        threw = true;
    }
    assert(threw);
    assert(std::abs(b.transform.position.x - 2.0f) < 1e-6f);
    assert(std::abs(c.transform.position.x - 3.0f) < 1e-6f);
    assert(std::abs(world.simulation_time() - 42.0) < 1e-9);
    assert(std::abs(world.config().gravity.z - 3.0f) < 1e-6f);
}

void case_snapshot_3d_checksum_and_joints_contacts() {
    physics3d::World world;
    world.create_body().static_body().at(0.0f, -0.5f, 0.0f).box(20.0f, 0.5f, 20.0f).build();
    world.create_body().dynamic().at(0.0f, 0.5f, 0.0f).box(0.5f, 0.5f, 0.5f).build();
    world.create_body().dynamic().at(0.0f, 1.5f, 0.0f).box(0.5f, 0.5f, 0.5f).build();
    auto &pivot = world.create_body().static_body().at(4.0f, 4.0f, 0.0f).sphere(0.2f).build();
    auto &pend = world.create_body().dynamic().at(5.0f, 4.0f, 0.0f).box(0.4f, 0.2f, 0.2f).build();
    world.add_hinge_joint_at(pivot, pend, {4.0f, 4.0f, 0.0f}, {0.0f, 0.0f, 1.0f});

    for (int i = 0; i < 20; ++i)
        world.step(1.0f / 60.0f);
    auto snap = tools::save_state(world, tools::SnapshotKind::Rollback, 20);
    assert(snap.verify_checksum());

    auto bad = snap;
    bad.payload[bad.payload.size() / 2] ^= 0xAAu;
    assert(!bad.verify_checksum());
    const uint64_t pre_hash = tools::compute_state_hash(world);
    assert(!tools::try_restore_state(world, bad));
    assert(tools::compute_state_hash(world) == pre_hash);

    for (int i = 0; i < 25; ++i)
        world.step(1.0f / 60.0f);
    const uint64_t expected = tools::compute_state_hash(world);

    tools::restore_state(world, snap);
    for (int i = 0; i < 25; ++i)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == expected);
}

void case_rollback_buffer_2d_rewind() {
    physics2d::World world;
    world.create_body().static_body().at(0, -0.5f).box(10, 0.5f).build();
    world.create_body().dynamic().at(0, 4).circle(0.5f).build();
    tools::RollbackBuffer ring(16);
    for (uint64_t frame = 0; frame < 20; ++frame) {
        ring.push(tools::save_state(world, tools::SnapshotKind::Rollback, frame));
        world.step(1.0f / 60.0f);
    }
    const uint64_t end_hash = tools::compute_state_hash(world);
    const auto *snap10 = ring.find(10);
    assert(snap10 != nullptr);
    tools::restore_state(world, *snap10);
    for (uint64_t frame = 10; frame < 20; ++frame)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == end_hash);
}

void case_rollback_buffer_3d_rewind() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    world.create_body().dynamic().at(0, 4, 0).sphere(0.5f).build();
    tools::RollbackBuffer ring(16);
    for (uint64_t frame = 0; frame < 20; ++frame) {
        ring.push(tools::save_state(world, tools::SnapshotKind::Rollback, frame));
        world.step(1.0f / 60.0f);
    }
    const uint64_t end_hash = tools::compute_state_hash(world);
    const auto *snap12 = ring.find(12);
    assert(snap12 != nullptr);
    tools::restore_state(world, *snap12);
    for (uint64_t frame = 12; frame < 20; ++frame)
        world.step(1.0f / 60.0f);
    assert(tools::compute_state_hash(world) == end_hash);
}

void case_determinism_2d_level1_repeat() {
    auto sim = []() {
        physics2d::World w;
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        for (int i = 0; i < 10; ++i)
            w.create_body().dynamic().at(-2.0f + i * 0.45f, 1.0f + i * 0.5f).box(0.3f, 0.3f).build();
        for (int s = 0; s < 90; ++s)
            w.step(1.0f / 60.0f);
        return tools::compute_state_hash(w);
    };
    assert(sim() == sim());
}

void case_determinism_3d_level1_repeat() {
    auto sim = []() {
        physics3d::World w;
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int i = 0; i < 8; ++i)
            w.create_body().dynamic().at(-1.5f + i * 0.45f, 1.0f + i * 0.5f, 0).box(0.3f, 0.3f, 0.3f).build();
        for (int s = 0; s < 60; ++s)
            w.step(1.0f / 60.0f);
        return tools::compute_state_hash(w);
    };
    assert(sim() == sim());
}

void case_recorder_2d_record_and_diff() {
    physics2d::World w1, w2;
    auto &b1 = w1.create_body().dynamic().at(0, 5).circle(0.5f).build();
    auto &b2 = w2.create_body().dynamic().at(0, 5).circle(0.5f).build();
    tools::PhysicsRecorder r1, r2;
    for (uint64_t i = 0; i < 10; ++i) {
        if (i == 6)
            b2.velocity.x += 1.0f;
        w1.step(1.0f / 60.0f);
        w2.step(1.0f / 60.0f);
        r1.record(w1, i);
        r2.record(w2, i);
    }
    const auto diff = tools::PhysicsRecorder::compare(r1, r2);
    assert(!diff.identical && diff.first_divergent_frame == 6);
    assert(r1.seek(w1, 0));
    assert(std::abs(b1.transform.position.y - 5.0f) < 0.05f);
}

void case_recorder_3d_record_and_diff() {
    physics3d::World w1, w2;
    w1.create_body().dynamic().at(0, 5, 0).sphere(0.5f).build();
    w2.create_body().dynamic().at(0, 5, 0).sphere(0.5f).build();
    tools::PhysicsRecorder r1, r2;
    for (uint64_t i = 0; i < 8; ++i) {
        w1.step(1.0f / 60.0f);
        w2.step(1.0f / 60.0f);
        r1.record(w1, i);
        r2.record(w2, i);
    }
    const auto diff = tools::PhysicsRecorder::compare(r1, r2);
    assert(diff.identical);
}

void case_debug_draw_2d_all_flags() {
    physics2d::World w;
    w.create_body().static_body().at(0, -0.5f).box(10, 0.5f).build();
    w.create_body().dynamic().at(0, 2).circle(0.5f).velocity(1, 0).build();
    w.step(1.0f / 60.0f);
    CountingDebug2D dbg;
    tools::debug_draw(w, dbg, tools::DebugDrawAll);
    assert(dbg.circles >= 1 && dbg.lines >= 1 && dbg.points >= 1);
}

void case_debug_draw_3d_all_flags() {
    physics3d::World w;
    w.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    auto &s = w.create_body().dynamic().at(0, 2, 0).sphere(0.5f).build();
    s.velocity = {1, 0, 0};
    w.step(1.0f / 60.0f);
    CountingDebug3D dbg;
    tools::debug_draw(w, dbg, tools::DebugDrawAll);
    assert(dbg.boxes >= 1 && dbg.spheres >= 1 && dbg.lines >= 1 && dbg.points >= 1);
}

void case_audit_world_2d_clean_and_nan() {
    physics2d::World w;
    auto &b = w.create_body().dynamic().at(0, 2).circle(0.5f).build();
    w.step(1.0f / 60.0f);
    assert(tools::audit_world(w).healthy());
    b.transform.position.x = std::numeric_limits<float>::quiet_NaN();
    assert(!tools::audit_world(w).healthy());
}

void case_audit_world_3d_clean_and_nan() {
    physics3d::World w;
    auto &b = w.create_body().dynamic().at(0, 2, 0).sphere(0.5f).build();
    w.step(1.0f / 60.0f);
    assert(tools::audit_world(w).healthy());
    b.velocity.y = std::numeric_limits<float>::infinity();
    assert(!tools::audit_world(w).healthy());
}

void case_deferred_command_queue_2d() {
    physics2d::World w;
    auto &b = w.create_body().dynamic().at(0, 2).circle(0.5f).build();
    const auto id = w.id(b);
    tools::DeferredCommandQueue2D q;
    q.enqueue([id](physics2d::World &world) {
        if (auto *ptr = world.body(id))
            ptr->velocity.x += 5.0f;
    });
    q.enqueue([](physics2d::World &world) {
        world.create_body().static_body().at(0, -1).box(5, 0.5f).build();
    });
    assert(q.pending() == 2);
    q.flush(w);
    assert(q.empty());
    assert(b.velocity.x > 4.0f && w.body_count() == 2);
}

void case_deferred_command_queue_3d() {
    physics3d::World w;
    auto &b = w.create_body().dynamic().at(0, 2, 0).sphere(0.5f).build();
    const auto id = w.id(b);
    tools::DeferredCommandQueue3D q;
    q.destroy_body(id);
    q.flush(w);
    assert(w.body_count() == 0);
}

void case_static_incremental_sync_2d() {
    physics2d::World w;
    w.mutable_config().track_direct_field_writes = false;
    auto &target = w.create_body().static_body().at(0.0f, 0.0f).box(0.5f, 0.5f).build();
    for (int i = 1; i < 2000; ++i)
        w.create_body().static_body().at(10.0f + (i % 50) * 2.5f, (i / 50) * 2.5f).box(0.4f, 0.4f).build();
    w.step(1.0f / 60.0f);

    auto h1 = w.raycast({-5.0f, 0.0f}, {1.0f, 0.0f}, 10.0f);
    assert(h1 && std::abs(h1->distance - 4.5f) < 0.05f);

    // Move target out of the ray path and verify incremental sync updates broadphase/raycast.
    target.set_position({0.0f, 8.0f});
    w.step(1.0f / 60.0f);
    assert(!w.raycast({-5.0f, 0.0f}, {1.0f, 0.0f}, 10.0f));
    auto h2 = w.raycast({-5.0f, 8.0f}, {1.0f, 0.0f}, 10.0f);
    assert(h2 && std::abs(h2->distance - 4.5f) < 0.05f);
}

void case_static_incremental_sync_3d() {
    physics3d::World w;
    w.mutable_config().track_direct_field_writes = false;
    auto &target = w.create_body().static_body().at(0.0f, 0.0f, 0.0f).box(0.5f, 0.5f, 0.5f).build();
    for (int i = 1; i < 2000; ++i)
        w.create_body().static_body().at(10.0f + (i % 20) * 2.5f, ((i / 20) % 10) * 2.5f, (i / 200) * 2.5f).box(0.4f, 0.4f, 0.4f).build();
    w.step(1.0f / 60.0f);

    auto h1 = w.raycast({-5.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10.0f);
    assert(h1 && std::abs(h1->distance - 4.5f) < 0.05f);

    target.set_position({0.0f, 8.0f, 0.0f});
    w.step(1.0f / 60.0f);
    assert(!w.raycast({-5.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10.0f));
    auto h2 = w.raycast({-5.0f, 8.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10.0f);
    assert(h2 && std::abs(h2->distance - 4.5f) < 0.05f);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"snapshot_2d_transform", case_snapshot_2d_transform},
        {"snapshot_2d_simulation", case_snapshot_2d_simulation},
        {"snapshot_2d_rollback_exact", case_snapshot_2d_rollback_exact},
        {"snapshot_2d_lifecycle_mismatch_atomic", case_snapshot_2d_lifecycle_mismatch_atomic},
        {"snapshot_2d_checksum_and_joints_contacts", case_snapshot_2d_checksum_and_joints_contacts},
        {"snapshot_3d_transform", case_snapshot_3d_transform},
        {"snapshot_3d_simulation", case_snapshot_3d_simulation},
        {"snapshot_3d_rollback_exact", case_snapshot_3d_rollback_exact},
        {"snapshot_3d_lifecycle_mismatch_atomic", case_snapshot_3d_lifecycle_mismatch_atomic},
        {"snapshot_3d_checksum_and_joints_contacts", case_snapshot_3d_checksum_and_joints_contacts},
        {"rollback_buffer_2d_rewind", case_rollback_buffer_2d_rewind},
        {"rollback_buffer_3d_rewind", case_rollback_buffer_3d_rewind},
        {"determinism_2d_level1_repeat", case_determinism_2d_level1_repeat},
        {"determinism_3d_level1_repeat", case_determinism_3d_level1_repeat},
        {"recorder_2d_record_and_diff", case_recorder_2d_record_and_diff},
        {"recorder_3d_record_and_diff", case_recorder_3d_record_and_diff},
        {"debug_draw_2d_all_flags", case_debug_draw_2d_all_flags},
        {"debug_draw_3d_all_flags", case_debug_draw_3d_all_flags},
        {"audit_world_2d_clean_and_nan", case_audit_world_2d_clean_and_nan},
        {"audit_world_3d_clean_and_nan", case_audit_world_3d_clean_and_nan},
        {"deferred_command_queue_2d", case_deferred_command_queue_2d},
        {"deferred_command_queue_3d", case_deferred_command_queue_3d},
        {"static_incremental_sync_2d", case_static_incremental_sync_2d},
        {"static_incremental_sync_3d", case_static_incremental_sync_3d},
    };
    int ran = 0;
    for (const auto &c : cases) {
        if (!only.empty() && only != c.name)
            continue;
        c.fn();
        ++ran;
    }
    assert(ran > 0);
    return 0;
}
