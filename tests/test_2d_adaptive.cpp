#include "test_2d_scene_registry.h"

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using namespace butter::physics2d;

static std::uint64_t hash_bytes(std::uint64_t h, const void *data, std::size_t size) {
    const auto *p = static_cast<const std::uint8_t *>(data);
    for (std::size_t i = 0; i < size; ++i) {
        h ^= p[i];
        h *= 1099511628211ull;
    }
    return h;
}

static std::uint64_t hash_scene(const scenes::SceneHandle &h) {
    std::uint64_t acc = 14695981039346656037ull;
    for (const Body *b : h.tracked_bodies) {
        acc = hash_bytes(acc, &b->transform.position.x, sizeof(float));
        acc = hash_bytes(acc, &b->transform.position.y, sizeof(float));
        acc = hash_bytes(acc, &b->transform.angle, sizeof(float));
        acc = hash_bytes(acc, &b->velocity.x, sizeof(float));
        acc = hash_bytes(acc, &b->velocity.y, sizeof(float));
        acc = hash_bytes(acc, &b->angular_velocity, sizeof(float));
    }
    return acc;
}

static std::uint64_t run_adaptive_hash(const std::string &name, int frames = 120) {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.analytic_load_warmstart = true;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto h = scenes::build_scene(name, world);
    const float dt = 1.0f / 60.0f;
    for (int f = 0; f < frames; ++f)
        world.step(dt);
    return hash_scene(h);
}

static void test_bit_exact_when_disabled() {
    for (const std::string &name : {"TallStack32", "Chaos300", "Chain24", "MixedIslands"}) {
        World::Config base_cfg;
        base_cfg.substeps = 4;
        base_cfg.solver_iterations = 8;
        base_cfg.lightweight_substeps = true;
        base_cfg.adaptive.enabled = false;

        World::Config off_cfg = base_cfg;
        off_cfg.adaptive.enabled = false;
        off_cfg.adaptive.analytic_load_warmstart = true; // ignored when enabled=false
        off_cfg.adaptive.motion_gated_detection = true;  // ignored when enabled=false

        World w1(base_cfg), w2(off_cfg);
        auto h1 = scenes::build_scene(name, w1);
        auto h2 = scenes::build_scene(name, w2);
        const float dt = 1.0f / 60.0f;
        for (int f = 0; f < 90; ++f) {
            w1.step(dt);
            w2.step(dt);
        }
        assert(hash_scene(h1) == hash_scene(h2));
    }
    std::cout << "[PASS] bit_exact_when_disabled\n";
}

static void test_deterministic_three_runs() {
    for (const std::string &name : {"TallStack32", "MixedIslands", "Chaos300", "SlowPlatformFastBody"}) {
        const std::uint64_t ref_hash = run_adaptive_hash(name, 120);
        for (int run = 1; run < 3; ++run)
            assert(run_adaptive_hash(name, 120) == ref_hash);
    }
    std::cout << "[PASS] deterministic_three_runs\n";
}

static void test_free_bodies_not_frozen() {
    World::Config cfg;
    cfg.gravity = {0.0f, -10.0f};
    cfg.substeps = 4;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto &b = world.create_body().dynamic().at(0.0f, 50.0f).box(0.5f, 0.5f).mass(1.0f).build();
    b.linear_damping = 0.0f;
    const float dt = 1.0f / 60.0f;
    for (int f = 0; f < 60; ++f)
        world.step(dt);
    assert(std::abs(b.velocity.y - (-10.0f)) < 1e-3f);
    assert(std::abs(b.transform.position.y - 45.0f) < 0.05f);
    std::cout << "[PASS] free_bodies_not_frozen\n";
}

static void test_bucket_demotion_and_stack_stability() {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto h = scenes::build_tall_stack(world, 32, "TallStack32");
    const float dt = 1.0f / 60.0f;

    std::size_t slow_frames = 0;
    for (int f = 0; f < 300; ++f) {
        for (Body *b : h.tracked_bodies) {
            if (b->sleeping) b->wake();
            b->sleep_counter = 0;
        }
        world.step(dt);
        if (world.step_statistics().slow_islands > 0)
            ++slow_frames;
    }
    assert(slow_frames > 100);
    const float drift_pct =
        std::abs(h.top_body->transform.position.y - h.expected_top_y) / h.expected_top_y * 100.0f;
    assert(drift_pct < 1.0f);
    std::cout << "[PASS] bucket_demotion_and_stack_stability (slow_frames=" << slow_frames
              << ", drift=" << drift_pct << "%)\n";
}

static void test_anti_tunneling_slow_platform_fast_body() {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.ccd.enabled = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto h = scenes::build_slow_platform_fast_body(world);
    const float dt = 1.0f / 60.0f;

    bool hit_observed = false;
    for (int f = 0; f < 300; ++f) {
        world.step(dt);
        if (h.projectile->velocity.x < 55.0f)
            hit_observed = true;
        if (h.projectile->transform.position.x > 2.0f)
            assert(hit_observed);
    }
    assert(hit_observed);
    float max_box_disp = 0.0f;
    for (std::size_t i = 0; i < 10; ++i)
        max_box_disp = std::max(max_box_disp, std::abs(h.tracked_bodies[i]->transform.position.x));
    assert(max_box_disp > 0.2f);
    std::cout << "[PASS] anti_tunneling_slow_platform_fast_body (max_box_disp=" << max_box_disp
              << "m)\n";
}

static void test_analytic_load_mass_ratio_and_chaos() {
    World::Config mr_cfg;
    mr_cfg.substeps = 4;
    mr_cfg.solver_iterations = 4;
    mr_cfg.lightweight_substeps = true;
    mr_cfg.adaptive.enabled = true;
    mr_cfg.adaptive.fast_substeps = 4;
    mr_cfg.adaptive.slow_substeps = 1;
    mr_cfg.adaptive.analytic_load_warmstart = true;

    World mr_world(mr_cfg);
    auto mr = scenes::build_mass_ratio(mr_world);
    std::size_t analytic_hits = 0;
    for (int f = 0; f < 180; ++f) {
        mr_world.step(1.0f / 60.0f);
        analytic_hits += mr_world.step_statistics().analytic_islands;
    }
    const float mr_drift =
        std::abs(mr.top_body->transform.position.y - mr.expected_top_y) / mr.expected_top_y * 100.0f;
    assert(analytic_hits > 0);
    assert(mr_drift < 1.5f);

    World::Config ch_cfg = mr_cfg;
    ch_cfg.solver_iterations = 8;
    World ch_world(ch_cfg);
    auto ch = scenes::build_chaos_300(ch_world);
    for (int f = 0; f < 120; ++f)
        ch_world.step(1.0f / 60.0f);
    for (const Body *b : ch.tracked_bodies) {
        assert(std::isfinite(b->transform.position.x) && std::isfinite(b->transform.position.y));
        assert(std::isfinite(b->velocity.x) && std::isfinite(b->velocity.y));
    }
    std::cout << "[PASS] analytic_load_mass_ratio_and_chaos (analytic_hits=" << analytic_hits
              << ", mr_drift=" << mr_drift << "%)\n";
}

static void test_render_snapshot_read_only() {
    // 1. With adaptive enabled
    World::Config cfg;
    cfg.substeps = 4;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;

    World w1(cfg), w2(cfg);
    auto h1 = scenes::build_mixed_islands(w1);
    auto h2 = scenes::build_mixed_islands(w2);

    const float dt = 1.0f / 60.0f;
    for (int f = 0; f < 60; ++f) {
        w1.step(dt);
        w2.step(dt);
        for (const Body *b : h2.tracked_bodies) {
            const Transform t0 = w2.sample_transform(*b, 0.0f);
            const Transform t5 = w2.sample_transform(*b, 0.5f);
            const Transform t1 = w2.sample_transform(*b, 1.0f);
            assert(std::isfinite(t0.position.x) && std::isfinite(t5.position.y));
            assert(std::abs(t1.position.x - b->transform.position.x) < 1e-6f);
            assert(std::abs(t1.position.y - b->transform.position.y) < 1e-6f);
        }
    }
    assert(hash_scene(h1) == hash_scene(h2));

    // 2. Standalone opt-in `render_interpolation = true` with `adaptive.enabled = false`
    World::Config rcfg;
    rcfg.render_interpolation = true;
    World rw(rcfg);
    auto &spinner = rw.create_body().dynamic().at(0.0f, 10.0f).box(0.5f, 0.5f)
                        .angle(3.10f).angular_velocity(12.0f).build();
    rw.step(dt);
    const Transform mid = rw.sample_transform(spinner, 0.5f);
    assert(std::isfinite(mid.angle));
    assert(std::abs(mid.angle - (3.10f + 0.1f)) < 0.05f);
    std::cout << "[PASS] render_snapshot_read_only\n";
}

static void test_body_destroy_slot_reuse() {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto h = scenes::build_mixed_islands(world);
    for (int f = 0; f < 40; ++f)
        world.step(1.0f / 60.0f);
    for (std::size_t i = 0; i < h.tracked_bodies.size(); i += 3)
        world.destroy_body(*h.tracked_bodies[i]);
    for (int f = 0; f < 60; ++f)
        world.step(1.0f / 60.0f);
    std::cout << "[PASS] body_destroy_slot_reuse\n";
}

// --- New tests from engineering review ---

// 1. Gating reference accumulates: a slow creeping body (~4 mm/frame) over 120
//    frames must NOT be permanently skipped; narrowphase must rebuild repeatedly
//    and stop cleanly against a static wall placed along its path.
static void test_gating_reference_accumulates() {
    World::Config cfg;
    cfg.single_detect = false; // exercise incremental refresh_moved_contacts gating
    cfg.incremental_contacts = true;
    cfg.broadphase_fat_margin = 0.04f; // 0.25 * 0.04 = 10 mm threshold
    cfg.substeps = 4;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;
    cfg.adaptive.motion_gate_max_skip_frames = 2;
    cfg.adaptive.demote_quiet_frames = 5;
    cfg.adaptive.promote_score = 0.5f;
    cfg.adaptive.demote_score = 0.35f;

    World world(cfg);
    scenes::add_ground(world, 60.0f, 1.0f, -1.0f);
    // Wall at x = 0.8 (left face at x = 0.7)
    world.create_body().static_body().at(0.8f, 0.5f).box(0.1f, 2.0f).friction(0.0f).build();
    // Box starts at x = 0.0 (right face at x = 0.5), 0.2 m gap from wall.
    // Moving at vx = 0.24 m/s -> 4 mm/frame (below 10 mm threshold!).
    auto &creeper = world.create_body().dynamic().at(0.0f, 0.5f).box(0.5f, 0.5f)
                        .mass(1.0f).friction(0.0f).build();
    creeper.linear_damping = 0.0f;

    const float dt = 1.0f / 60.0f;
    // Settle into Slow bucket first
    for (int f = 0; f < 15; ++f) {
        creeper.wake();
        creeper.sleep_counter = 0;
        world.step(dt);
    }
    assert(world.step_statistics().slow_islands > 0);

    std::size_t narrow_rebuilds = 0;
    for (int f = 0; f < 120; ++f) {
        creeper.wake();
        creeper.sleep_counter = 0;
        // Maintain gentle 4 mm/frame creep toward the wall
        if (creeper.transform.position.x < 0.19f)
            creeper.velocity.x = 0.24f;
        world.step(dt);
        if (world.step_statistics().narrow_tests > 0)
            ++narrow_rebuilds;
        // Must NEVER tunnel past the wall (right face must stay <= 0.72)
        assert(creeper.transform.position.x + 0.5f < 0.75f);
    }
    // Over 120 frames with max_skip=2 and 10 mm threshold, must have rebuilt many times
    assert(narrow_rebuilds >= 30);
    std::cout << "[PASS] gating_reference_accumulates (narrow_rebuilds=" << narrow_rebuilds
              << ", final_x=" << creeper.transform.position.x << ")\n";
}

// 2. Two slow islands converging at ~4 mm/frame each (relative 8 mm/frame).
static void test_converging_slow_islands() {
    World::Config cfg;
    cfg.single_detect = false;
    cfg.incremental_contacts = true;
    cfg.broadphase_fat_margin = 0.03f; // thresh = 7.5 mm -> each 4 mm < 7.5, sum 8 mm >= 7.5!
    cfg.substeps = 4;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;
    cfg.adaptive.demote_quiet_frames = 5;
    cfg.adaptive.promote_score = 0.5f;
    cfg.adaptive.demote_score = 0.35f;

    World world(cfg);
    scenes::add_ground(world, 60.0f, 1.0f, -1.0f);
    auto &left = world.create_body().dynamic().at(-0.65f, 0.5f).box(0.5f, 0.5f)
                     .mass(1.0f).friction(0.0f).build();
    auto &right = world.create_body().dynamic().at(0.65f, 0.5f).box(0.5f, 0.5f)
                      .mass(1.0f).friction(0.0f).build();
    left.linear_damping = right.linear_damping = 0.0f;

    const float dt = 1.0f / 60.0f;
    for (int f = 0; f < 12; ++f) {
        left.wake(); right.wake();
        left.sleep_counter = right.sleep_counter = 0;
        world.step(dt);
    }
    left.velocity.x = 0.24f;
    right.velocity.x = -0.24f;
    for (int f = 0; f < 80; ++f) {
        left.wake(); right.wake();
        left.sleep_counter = right.sleep_counter = 0;
        world.step(dt);
        // Boxes must never pass through each other: center distance >= 0.95 m
        const float dist = right.transform.position.x - left.transform.position.x;
        assert(dist > 0.95f);
    }
    std::cout << "[PASS] converging_slow_islands (final_dist="
              << (right.transform.position.x - left.transform.position.x) << "m)\n";
}

// 3. slow_substeps == fast_substeps == 4 vs baseline: dual-bucket skeleton must
//    preserve dynamics within tight tolerance.
static void test_adaptive_slow_equals_fast() {
    World::Config base_cfg;
    base_cfg.substeps = 4;
    base_cfg.solver_iterations = 8;
    base_cfg.lightweight_substeps = true;

    World::Config ad_cfg = base_cfg;
    ad_cfg.adaptive.enabled = true;
    ad_cfg.adaptive.fast_substeps = 4;
    ad_cfg.adaptive.slow_substeps = 4;

    for (const std::string &name : {"TallStack32", "Chain24"}) {
        World w1(base_cfg), w2(ad_cfg);
        auto h1 = scenes::build_scene(name, w1);
        auto h2 = scenes::build_scene(name, w2);
        const float dt = 1.0f / 60.0f;
        for (int f = 0; f < 120; ++f) {
            w1.step(dt);
            w2.step(dt);
        }
        float max_diff = 0.0f;
        for (std::size_t i = 0; i < h1.tracked_bodies.size(); ++i) {
            const float d = (h1.tracked_bodies[i]->transform.position -
                             h2.tracked_bodies[i]->transform.position).length();
            max_diff = std::max(max_diff, d);
        }
        assert(max_diff < 0.02f);
    }
    std::cout << "[PASS] adaptive_slow_equals_fast\n";
}

// 4. Sustained bullet resting/pressing on a slow stack: CCD masking must never
//    swallow normal velocity or let the bullet sink into the stack.
static void test_sustained_bullet_on_slow_stack() {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.ccd.enabled = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.motion_gated_detection = true;

    World world(cfg);
    auto h = scenes::build_tall_stack(world, 6, "SmallStack6");
    auto &heavy_bullet = world.create_body().dynamic().at(0.0f, 6.5f).box(0.45f, 0.45f)
                             .mass(5.0f).friction(0.6f).bullet(true).build();
    const float dt = 1.0f / 60.0f;
    for (int f = 0; f < 240; ++f) {
        for (Body *b : h.tracked_bodies) { b->wake(); b->sleep_counter = 0; }
        heavy_bullet.wake();
        heavy_bullet.sleep_counter = 0;
        world.step(dt);
        // Bullet must stay on top of the 6-box stack (y ~ 6.45), never sink below 6.0
        assert(heavy_bullet.transform.position.y > 6.0f);
    }
    std::cout << "[PASS] sustained_bullet_on_slow_stack (bullet_y="
              << heavy_bullet.transform.position.y << "m)\n";
}

// 5. 1000 frames of repeated demote/promote cycles: verify no height loss or
//    impulse spikes across transitions.
static void test_repeated_demote_promote_1000_frames() {
    World::Config cfg;
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.demote_quiet_frames = 10;

    World world(cfg);
    auto h = scenes::build_tall_stack(world, 16, "Stack16");
    const float dt = 1.0f / 60.0f;

    std::size_t promotions = 0, demotions = 0;
    for (int f = 0; f < 1000; ++f) {
        for (Body *b : h.tracked_bodies) { b->wake(); b->sleep_counter = 0; }
        // Every 40 frames, apply a tiny vertical tap to force promote -> demote cycles
        if (f > 20 && f % 40 == 0)
            h.top_body->velocity.y += 0.35f;
        world.step(dt);
        promotions += world.step_statistics().promoted_islands;
        demotions += world.step_statistics().demoted_islands;
        // No NaNs or impulse explosions
        assert(std::isfinite(h.top_body->transform.position.y));
        assert(std::abs(h.top_body->velocity.y) < 5.0f);
    }
    assert(promotions >= 10 && demotions >= 10);
    const float drift_pct =
        std::abs(h.top_body->transform.position.y - h.expected_top_y) / h.expected_top_y * 100.0f;
    assert(drift_pct < 1.0f);
    std::cout << "[PASS] repeated_demote_promote_1000_frames (promotions=" << promotions
              << ", demotions=" << demotions << ", drift=" << drift_pct << "%)\n";
}

// 6. Cache impulse unit invariant: after a Slow frame, stored normal impulse sum
//    must equal sum_{i=1..N} i * m * g * fast_window (within 2%), proving cache
//    always stores `fast_window` units.
static void test_cached_impulse_unit_invariant() {
    World::Config cfg;
    cfg.gravity = {0.0f, -10.0f};
    cfg.substeps = 4;
    cfg.solver_iterations = 8;
    cfg.lightweight_substeps = true;
    cfg.adaptive.enabled = true;
    cfg.adaptive.fast_substeps = 4;
    cfg.adaptive.slow_substeps = 1;
    cfg.adaptive.demote_quiet_frames = 10;

    World world(cfg);
    const int N = 8;
    auto h = scenes::build_tall_stack(world, N, "Stack8");
    const float dt = 1.0f / 60.0f;
    const float fast_window = dt / 4.0f;

    bool checked_slow = false;
    for (int f = 0; f < 60; ++f) {
        for (Body *b : h.tracked_bodies) { b->wake(); b->sleep_counter = 0; }
        world.step(dt);
        if (world.step_statistics().slow_islands > 0 && f >= 30) {
            // Expected total normal impulse across all N contacts in fast_window units:
            // contact k (from top, 1..N) carries k * m * g * fast_window -> N*(N+1)/2 * m * g * fast_window
            const double expected = double(N * (N + 1) / 2) * 1.0 * 10.0 * double(fast_window);
            const double actual = world.total_active_normal_impulse();
            const double rel_err = std::abs(actual - expected) / expected;
            assert(rel_err < 0.02);
            checked_slow = true;
            break;
        }
    }
    assert(checked_slow);
    std::cout << "[PASS] cached_impulse_unit_invariant\n";
}

int main(int argc, char **argv) {
    // Cross-process determinism mode: print hash for a single scene and exit.
    if (argc == 3 && std::string(argv[1]) == "--hash-only") {
        std::cout << run_adaptive_hash(argv[2], 120) << "\n";
        return 0;
    }

    test_bit_exact_when_disabled();
    test_deterministic_three_runs();
    test_free_bodies_not_frozen();
    test_bucket_demotion_and_stack_stability();
    test_anti_tunneling_slow_platform_fast_body();
    test_analytic_load_mass_ratio_and_chaos();
    test_render_snapshot_read_only();
    test_body_destroy_slot_reuse();
    test_gating_reference_accumulates();
    test_converging_slow_islands();
    test_adaptive_slow_equals_fast();
    test_sustained_bullet_on_slow_stack();
    test_repeated_demote_promote_1000_frames();
    test_cached_impulse_unit_invariant();
    std::cout << "All 14 adaptive solver tests passed.\n";
    return 0;
}
