#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

static void test_ccd_no_tunneling() {
    World::Config cfg = World::Config::game_default();
    cfg.gravity = {0, 0, 0};
    World world(cfg);

    // Thin static wall at x = 2.0 (thickness 0.1).
    world.create_body().static_body().at(2.0f, 0.0f, 0.0f).box(0.05f, 5.0f, 5.0f).build();
    // High-speed bullet moving 120 m/s (2m per 1/60s step — 20x thicker than wall).
    Body &bullet = world.create_body()
                       .dynamic()
                       .bullet(true)
                       .at(0.0f, 0.0f, 0.0f)
                       .sphere(0.2f)
                       .velocity(120.0f, 0.0f, 0.0f)
                       .restitution(0.0f)
                       .build();

    for (int i = 0; i < 5; ++i)
        world.step(1.0f / 60.0f);

    // Bullet must NOT have tunneled past x = 2.0.
    assert(bullet.transform.position.x < 2.0f);
}

static void test_ccd_tall_kinematic_wall() {
    for (bool broadphase : {false, true}) {
        auto cfg = World::Config::game_default();
        cfg.gravity = {};
        cfg.enable_broadphase = broadphase;
        World w(cfg);
        w.create_body().kinematic().at(-2, 0, 0).box(0.05f, 20, 5)
            .velocity(240, 0, 0).restitution(1).friction(0).build();
        Body &ball = w.create_body().dynamic().bullet().sphere(0.2f)
                         .restitution(1).friction(0).damping(0, 0).build();
        w.step(1.0f / 60);
        assert(w.ccd_statistics().toi_hits >= 1);
        assert(std::abs(ball.velocity.x - 480) < 1);
        assert(std::abs(ball.transform.position.x - 4.5f) < 0.02f);
    }
}

static void test_ccd_bullet_on_either_body() {
    for (bool broadphase : {false, true}) {
        for (bool moving_bullet : {false, true}) {
            auto cfg = World::Config::game_default();
            cfg.gravity = {};
            cfg.enable_broadphase = broadphase;
            World w(cfg);
            Body &mover = w.create_body().dynamic().at(-2, 0, 0).sphere(0.2f)
                              .bullet(moving_bullet).mass(1).velocity(240, 0, 0)
                              .restitution(1).friction(0).damping(0, 0).build();
            Body &target = w.create_body().dynamic().sphere(0.2f).bullet(!moving_bullet)
                               .mass(1).restitution(1).friction(0).damping(0, 0).build();
            w.step(1.0f / 60);
            assert(w.ccd_statistics().toi_hits == 1);
            assert(!w.ccd_statistics().limited);
            assert(std::abs(mover.velocity.x) < 1);
            assert(std::abs(target.velocity.x - 240) < 1);
            assert(std::abs(target.transform.position.x - 2.4f) < 0.01f);
        }
    }
}

static void test_ccd_budget_preserves_free_motion() {
    for (bool broadphase : {false, true}) {
        World::Config cfg;
        cfg.gravity = {};
        cfg.enable_broadphase = broadphase;
        World w(cfg);
        for (float x : {0.0f, 2.0f})
            w.create_body().static_body().at(x, 0, 0).box(0.05f, 5, 5)
                .restitution(1).friction(0).build();
        Body &bouncing = w.create_body().dynamic().bullet().at(1, 0, 0).sphere(0.2f)
                             .velocity(1200, 0, 0).restitution(1).friction(0).damping(0, 0).build();
        Body &free = w.create_body().dynamic().at(0, 100, 0).sphere(0.2f)
                         .velocity(60, 0, 0).damping(0, 0).build();
        w.step(1.0f / 60);
        assert(w.ccd_statistics().substeps == static_cast<std::size_t>(cfg.ccd.max_substeps));
        assert(w.ccd_statistics().limited);
        // The ninth impact is 0.75 + 8 * 1.5 metres along the ball's path.
        assert(std::abs(w.ccd_statistics().advanced_time - 12.75f / 1200) < 1.0e-4f);
        assert(std::abs(w.simulation_time() - 1.0 / 60) < 1.0e-6);
        assert(bouncing.transform.position.x >= 0.249f && bouncing.transform.position.x <= 1.751f);
        assert(std::abs(free.transform.position.x - 1) < 1.0e-4f);
    }
}

static void test_ccd_sync_between_substeps() {
    for (bool adaptive : {false, true}) {
        for (bool broadphase : {false, true}) {
            World::Config cfg;
            cfg.gravity = {};
            cfg.enable_broadphase = broadphase;
            cfg.lightweight_substeps = true;
            cfg.substeps = 2;
            cfg.adaptive.enabled = adaptive;
            cfg.adaptive.fast_substeps = cfg.adaptive.slow_substeps = 2;
            World w(cfg);
            // In the first quarter-second the target moves to x=2. Its
            // acceleration cancels its remaining x velocity in the second.
            Body &target = w.create_body().sphere(0.2f).mass(1).velocity(16, 0, 0)
                               .damping(0, 0).friction(0).restitution(1).build();
            target.apply_force({-32, 0, 0});
            w.create_body().at(2, -4, 0).sphere(0.2f).mass(1).velocity(0, 12, 0)
                .damping(0, 0).friction(0).restitution(1).build();
            w.step(0.5f);
            assert(w.ccd_statistics().toi_hits == 1);
            assert(std::abs(target.velocity.y - 12) < 0.01f);
            assert(std::abs(target.transform.position.y - 2.4f) < 0.01f);
        }
    }
}

static void test_ccd_separating_spinning_contact() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.ccd.max_substeps = 1;
    World w(cfg);
    w.create_body().static_body().at(1.0005f, 0, 0).sphere(0.5f).build();
    Body &ball = w.create_body().sphere(0.5f).velocity(-1, 0, 0)
                     .angular_velocity(8, 0, 0).damping(0, 0).build();
    w.step(0.125f);
    assert(w.ccd_statistics().substeps == 0);
    assert(!w.ccd_statistics().limited);
    assert(std::abs(ball.transform.position.x + 0.125f) < 1.0e-5f);
}

static void test_ccd_sparse_movers() {
    constexpr int count = 128;
    for (int axis = 0; axis < 3; ++axis) {
        World::Config cfg;
        cfg.gravity = {};
        World w(cfg);
        for (int i = 0; i < count; ++i) {
            Vec3 position{};
            position[axis] = float(i) * 3;
            w.create_body().at(position).sphere(0.2f).velocity(0.1f, 0, 0).damping(0, 0).build();
        }
        for (int step = 0; step < 2; ++step) {
            w.step(1.0f / 60);
            const auto &stats = w.ccd_statistics();
            assert(stats.sweeps == 0);
            assert(stats.fast_rejections <= count);
        }
    }
}

static void test_ccd_regressions() {
    // CCD hit on one body must NOT stall unrelated moving bodies (bullets_only=false).
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = false;
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 5, 5).build();
        w.create_body().dynamic().at(0, 0, 0).sphere(0.2f).velocity(120, 0, 0).damping(0, 0).build();
        Body &bystander = w.create_body().dynamic().at(0, 20, 0).sphere(0.2f).velocity(1.0f, 0, 0).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(bystander.transform.position.x > 0.01f);
    }
    // Trigger wall must NOT block a fast CCD sphere.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = false;
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 5, 5).trigger(true).build();
        Body &ball = w.create_body().dynamic().at(0, 0, 0).sphere(0.2f).velocity(240, 0, 0).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(ball.transform.position.x > 3.0f);
    }
    // CCD uses actual fixture shape + composed local offset (not body origin).
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = false;
        World w(cfg);
        Body &wall = w.create_empty_body();
        wall.type = BodyType::Static;
        wall.transform.position = {0, 0, 0};
        Fixture wf{};
        wf.shape = Box{{0.05f, 5.0f, 5.0f}};
        wf.local.position = {2.0f, 0.0f, 0.0f};
        w.add_fixture(wall, wf);

        Body &ball = w.create_body().dynamic().at(-1.0f, 0, 0).sphere(0.2f).velocity(240, 0, 0).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        // Should stop near x = 1.75 (2.0 - 0.05 - 0.2), NOT near x = -0.25.
        assert(ball.transform.position.x > 1.0f && ball.transform.position.x < 2.0f);
    }
    // Full elastic 3D CCD collision bounces off wall instead of stalling.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = false;
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 5, 5).restitution(1.0f).build();
        Body &ball = w.create_body().dynamic().at(0, 0, 0).sphere(0.2f)
                         .velocity(240, 0, 0).restitution(1.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(ball.velocity.x < -100.0f);
        w.step(1.0f / 60.0f);
        assert(ball.transform.position.x < 1.0f);
    }
    // 3D CCD calls on_pre_solve and lets disabled contacts pass through.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = false;
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 5, 5).build();
        Body &ball = w.create_body().dynamic().at(0, 0, 0).sphere(0.2f)
                         .velocity(240, 0, 0).damping(0, 0).build();
        int pre_calls = 0;
        w.on_pre_solve = [&](World::PreSolveContact &c) {
            ++pre_calls;
            c.enabled = false;
        };
        w.step(1.0f / 60.0f);
        assert(pre_calls >= 1);
        assert(ball.transform.position.x > 3.0f);
    }
    // Equal-mass dynamic-vs-dynamic CCD integrates both bodies with exact TOI + remaining time.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        World w(cfg);
        Body &a = w.create_body().dynamic().bullet(true).at(0, 0, 0).sphere(0.2f)
                      .mass(1.0f).velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        Body &b = w.create_body().dynamic().at(2.0f, 0, 0).sphere(0.2f)
                      .mass(1.0f).velocity(0, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(std::abs(a.velocity.x) < 1.0f);
        assert(std::abs(b.velocity.x - 240.0f) < 1.0f);
        assert(std::abs(a.transform.position.x - 1.6f) < 0.05f);
        assert(std::abs(b.transform.position.x - 4.4f) < 0.05f);
    }
    // Sleeping dynamic target wakes and participates with its real mass in CCD.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        World w(cfg);
        Body &target = w.create_body().dynamic().at(2.0f, 0, 0).sphere(0.2f)
                           .mass(1.0f).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        // Let target go to sleep naturally.
        for (int i = 0; i < 40; ++i)
            w.step(1.0f / 60.0f);
        assert(target.sleeping);

        Body &bullet = w.create_body().dynamic().bullet(true).at(0, 0, 0).sphere(0.2f)
                           .mass(1.0f).velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(!target.sleeping);
        assert(std::abs(bullet.velocity.x) < 1.0f);
        assert(std::abs(target.velocity.x - 240.0f) < 1.0f);
    }
    // Co-moving lateral velocity on central frictionless CCD collision produces zero spin.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        World w(cfg);
        Body &a = w.create_body().dynamic().bullet(true).at(0, 0, 0).sphere(0.2f)
                      .mass(1.0f).velocity(240, 30, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        Body &b = w.create_body().dynamic().at(2.0f, 0, 0).sphere(0.2f)
                      .mass(1.0f).velocity(0, 30, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(a.angular_velocity.length() < 1e-2f);
        assert(b.angular_velocity.length() < 1e-2f);
    }
    // Multi-bounce CCD between two walls at x=0 and x=2 in a single 1/60s step.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        World w(cfg);
        w.create_body().static_body().at(0.0f, 0, 0).box(0.05f, 5, 5).restitution(1.0f).friction(0.0f).build();
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 5, 5).restitution(1.0f).friction(0.0f).build();
        Body &ball = w.create_body().dynamic().bullet(true).at(1.0f, 0, 0).sphere(0.2f)
                         .velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(w.ccd_statistics().toi_hits >= 2);
        assert(ball.transform.position.x > 0.05f && ball.transform.position.x < 1.95f);
    }
    // Two bullets simultaneously hitting the same kinematic wall BOTH bounce (neither tunnels).
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        World w(cfg);
        w.create_body().kinematic().at(2.0f, 0, 0).box(0.05f, 10, 5)
            .velocity(0, 1.0f, 0).restitution(1.0f).friction(0.0f).build();
        Body &b1 = w.create_body().dynamic().bullet(true).at(0, 0, 0).sphere(0.2f)
                       .velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        Body &b2 = w.create_body().dynamic().bullet(true).at(0, 3.0f, 0).sphere(0.2f)
                       .velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(b1.transform.position.x < 2.0f && b1.velocity.x < -100.0f);
        assert(b2.transform.position.x < 2.0f && b2.velocity.x < -100.0f);
    }
    // Crossing high-speed trajectories under broadphase collide at origin and exchange velocities.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.enable_broadphase = true;
        World w(cfg);
        Body &bx = w.create_body().dynamic().bullet(true).at(-2.0f, 0, 0).sphere(0.2f)
                       .mass(1.0f).velocity(240, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        Body &by = w.create_body().dynamic().bullet(true).at(0, -2.0f, 0).sphere(0.2f)
                       .mass(1.0f).velocity(0, 240, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(w.ccd_statistics().toi_hits >= 1);
        assert(bx.velocity.y > 100.0f && by.velocity.x > 100.0f);
    }
    // 9 balls simultaneously hitting a wall at x=2 with max_substeps=8 ALL bounce (batched TOI).
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.max_substeps = 8;
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0, 0).box(0.05f, 30, 5).restitution(1.0f).build();
        std::vector<Body *> balls;
        for (int k = 0; k < 9; ++k) {
            balls.push_back(&w.create_body().dynamic().bullet(true).at(0, float(k) * 2.0f - 8.0f, 0)
                                 .sphere(0.2f).velocity(240, 0, 0).restitution(1.0f).damping(0, 0).build());
        }
        w.step(1.0f / 60.0f);
        assert(w.ccd_statistics().toi_hits == 9);
        for (Body *b : balls) {
            assert(b->transform.position.x < 2.0f && b->velocity.x < -100.0f);
        }
    }
    // Body stops mid-frame at x=1.6 after hitting B, then C hits A from side (broadphase ON == OFF).
    {
        auto run_three_ball = [](bool use_bp) -> Vec3 {
            World::Config cfg;
            cfg.gravity = {0, 0, 0};
            cfg.enable_broadphase = use_bp;
            World w(cfg);
            Body &a = w.create_body().dynamic().bullet(true).at(0.0f, 0.0f, 0.0f).sphere(0.2f)
                          .mass(1.0f).velocity(240.0f, 0.0f, 0.0f).restitution(1.0f).friction(0.0f).damping(0, 0).build();
            w.create_body().dynamic().at(2.0f, 0.0f, 0.0f).sphere(0.2f)
                .mass(1.0f).velocity(0.0f, 0.0f, 0.0f).restitution(1.0f).friction(0.0f).damping(0, 0).build();
            // A arrives & stops at x=1.6 at t=0.4/60s; C starts at (1.6, -2.5) with vy=240 and reaches y=-0.4 at t=0.525/60s.
            w.create_body().dynamic().bullet(true).at(1.6f, -2.5f, 0.0f).sphere(0.2f)
                .mass(1.0f).velocity(0.0f, 240.0f, 0.0f).restitution(1.0f).friction(0.0f).damping(0, 0).build();
            w.step(1.0f / 60.0f);
            assert(w.ccd_statistics().toi_hits >= 2);
            return a.velocity;
        };
        const Vec3 v_off = run_three_ball(false);
        const Vec3 v_on = run_three_ball(true);
        assert(v_off.y > 200.0f);
        assert((v_on - v_off).length() < 1e-2f);
    }
    // Fast moving kinematic wall sweeps into stationary dynamic bullet sphere at x=0.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.ccd.bullets_only = true;
        World w(cfg);
        w.create_body().kinematic().at(-2.0f, 0, 0).box(0.05f, 5, 5)
            .velocity(240.0f, 0, 0).restitution(1.0f).friction(0.0f).build();
        Body &ball = w.create_body().dynamic().bullet(true).at(0.0f, 0, 0).sphere(0.2f)
                         .mass(1.0f).velocity(0, 0, 0).restitution(1.0f).friction(0.0f).damping(0, 0).build();
        w.step(1.0f / 60.0f);
        assert(w.ccd_statistics().toi_hits >= 1);
        assert(ball.velocity.x > 200.0f);
        assert(ball.transform.position.x > 2.0f);
    }
}

static void test_mesh_sweep_and_thin_wall_control() {
    for (bool mesh : {false, true}) {
        for (bool enabled : {false, true}) {
            World::Config cfg;
            cfg.gravity = {};
            cfg.ccd.enabled = enabled;
            World w(cfg);
            auto wall = w.create_body();
            wall.static_body().at(2, 0, 0);
            if (mesh) wall.mesh({{0,-3,-3},{0,3,-3},{0,0,3}}, {{0,1,2}});
            else wall.box(0.025f, 3, 3);
            wall.build();
            auto &ball = w.create_body().bullet().sphere(0.2f).velocity(240, 0, 0).damping(0, 0).build();
            w.step();
            if (enabled) {
                assert(w.ccd_statistics().toi_hits > 0 && ball.transform.position.x < 1.81f);
            } else {
                assert(ball.transform.position.x > 3.9f);
            }
        }
    }
}

static void test_separate_island_budgets() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.ccd.max_substeps = 1;
    World w(cfg);
    for (float z : {0.f, 100.f}) {
        w.create_body().static_body().at(2, 0, z).box(0.05f, 1, 1).restitution(1).build();
    }
    w.create_body().static_body().at(-2, 0, 0).box(0.05f, 1, 1).restitution(1).build();
    w.create_body().sphere(0.2f).velocity(100,0,0).damping(0,0).restitution(1).build();
    auto &other = w.create_body().at(0,0,100).sphere(0.2f).velocity(25,0,0).damping(0,0).restitution(1).build();
    w.step(0.1f);
    assert(w.ccd_statistics().swept_islands == 2 && w.ccd_statistics().budget_exhausted == 1);
    assert(w.ccd_statistics().remaining_time > 0 && other.velocity.x < -24.9f);
    assert(std::abs(other.transform.position.x - 1.f) < 0.01f);
}

static void test_iteration_failure_is_local() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.ccd.max_toi_iterations = 0;
    World w(cfg);
    w.create_body().static_body().at(2, 0, 0).box(0.05f, 2, 2).build();
    auto &bullet = w.create_body().sphere(0.2f).velocity(240, 0, 0).bullet().damping(0, 0).build();
    auto &free = w.create_body().at(0, 100, 0).sphere(0.2f).velocity(3, 0, 0).damping(0, 0).build();
    w.step();
    const auto &stats = w.ccd_statistics();
    assert(stats.nonconvergent > 0 && stats.limited && stats.budget_exhausted == 0);
    assert(stats.remaining_time > 0.016f && stats.toi_hits == 0);
    assert(stats.diagnostic_count == 1 && stats.diagnostics[0].reason == CcdFailure::NonConvergence);
    assert(stats.diagnostics[0].body_a == bullet.slot && stats.diagnostics[0].remaining_time == stats.remaining_time);
    assert(bullet.transform.position.x == 0 && std::abs(free.transform.position.x - 0.05f) < 1e-6f);
}

static void test_projection_guard() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.position_iterations = 8;
    World w(cfg);
    auto &anchor = w.create_body().static_body().at(2, 0, 0).sphere(0.01f).build();
    auto &bead = w.create_body().at(-0.16f, 0, 0).sphere(0.03f).bullet().build();
    w.create_body().static_body().box(0.005f, 1, 1).build();
    w.add_ball_socket_joint_at(anchor, bead, bead.transform.position);
    anchor.set_transform({{4,0,0}, {}});
    w.step();
    assert(bead.transform.position.x <= -0.034f);
    assert(bead.transform.position.x > -0.16f);
}

static void test_translating_sphere_box_features() {
    const Shape sphere = Sphere{0.2f}, box = Box{{0.5f, 1, 1}};
    const Quat rotation = Quat::from_axis_angle({0, 0, 1}, kPi / 2);
    const ShapeSweep wall{&box, {{1, 2, 0}, rotation}, {{1, 3, 0}, rotation},
                          2, {{0, 1, 0}, {}}};
    const ShapeSweep ball{&sphere, {{-1, 0, 0}, {}}, {{-1, 4, 0}, {}}, 1, {{1, 0, 0}, {}}};
    const auto hit = sweep_shapes(ball, wall), reverse = sweep_shapes(wall, ball);
    assert(hit.hit && reverse.hit && std::abs(hit.fraction - 1.3f / 3) < 0.001f);
    assert(hit.normal.y > 0.999f && reverse.normal.y < -0.999f);
    assert(std::abs(hit.point.y - (1.5f + hit.fraction)) < 0.001f);
    assert((hit.point - reverse.point).length() < 1e-5f);

    const ShapeSweep fixed{&box, {}, {}, 2};
    ShapeSweep corner{&sphere, {{-2, 1.15f, 1.15f}, {}}, {{2, 1.15f, 1.15f}, {}}, 0.2f};
    assert(!sweep_shapes(corner, fixed).hit); // Crosses the expanded AABB but misses the rounded corner.
    corner.start.position.z = corner.end.position.z = 0;
    const auto edge = sweep_shapes(corner, fixed);
    const float x = -0.5f - std::sqrt(0.2f * 0.2f - 0.15f * 0.15f);
    assert(edge.hit && std::abs(edge.fraction - (x + 2) / 4) < 0.001f);
    assert(edge.normal.x > 0.6f && edge.normal.y < -0.7f);
}

static void test_trigger_only_motion_and_static_scan() {
    // Exercise the direct sparse static scan, the populated tree and the exhaustive reference.
    for (bool broadphase : {false, true}) {
        for (int obstacles : {1, 8}) {
            World::Config cfg;
            cfg.gravity = {};
            cfg.enable_broadphase = broadphase;
            World world(cfg);
            for (int i = 0; i < obstacles; ++i)
                world.create_body().static_body().at(2, 8.f*i, 0).box(.05f, 2, 2).build();
            auto &trigger = world.create_body().at(0, 0, 0).sphere(.2f).trigger(true).bullet()
                                .velocity(240,0,0).angular_velocity(0,0,1.e-8f).damping(0,0).build();
            world.step(1.f/60);
            assert(std::abs(trigger.transform.position.x - 4.f) < 1e-5f);
            assert(same_quat(trigger.transform.rotation, Quat::identity()));
            assert(world.ccd_statistics().toi_hits == 0);
            auto &solid = world.create_body().sphere(.2f).bullet().velocity(240,0,0).damping(0,0).build();
            world.step(1.f/60);
            assert(std::abs(solid.transform.position.x - 1.75f) < .002f);
            assert(std::abs(trigger.transform.position.x - 8.f) < 1e-5f);
        }
    }
}

// A projectile may reverse within the segment its proxy has just crossed.
static void steady_proxy_motion() {
    DynamicTree tree;
    constexpr float margin = .05f;
    const AABB start{{0, 0, 0}, {1, 1, 1}};
    const auto id = tree.create_proxy(start, 1, margin);
    int reinserts = 0;
    for (int i = 1; i <= 120; ++i) {
        const Vec3 offset{.01f * i, 0, 0};
        const AABB box{start.min + offset, start.max + offset};
        reinserts += tree.move_proxy(id, box, {.01f, 0, 0}, margin);
        const auto &fat = tree.fat_bounds(id);
        assert(contains(fat, box));
        assert(fat.min.y == -margin && fat.max.y == 1 + margin);
    }
    assert(reinserts > 0 && reinserts <= 9);
}

static void test_reversing_proxy_reuses_tree_leaf() {
    DynamicTree tree;
    const AABB start{{-.2f,-.2f,-.2f},{.2f,.2f,.2f}};
    const Vec3 delta{1.75f,0,0};
    const AABB end{start.min + delta, start.max + delta};
    const auto leaf = tree.create_proxy(start, 17, .05f);
    assert(tree.move_proxy(leaf, end, delta, .05f));
    for (int i = 0; i < 8; ++i) {
        assert(!tree.move_proxy(leaf, start, -delta, .05f));
        assert(!tree.move_proxy(leaf, end, delta, .05f));
    }
    const AABB distant{start.min + 10 * delta, start.max + 10 * delta};
    assert(tree.move_proxy(leaf, distant, 9 * delta, .05f));
    bool found = false;
    tree.query(distant, [&](auto id) { found |= id == 17; });
    assert(found);
}

int main() {
    steady_proxy_motion();
    test_reversing_proxy_reuses_tree_leaf();
    test_trigger_only_motion_and_static_scan();
    test_translating_sphere_box_features();
    test_iteration_failure_is_local();
    test_projection_guard();
    test_mesh_sweep_and_thin_wall_control();
    test_separate_island_budgets();
    test_ccd_no_tunneling();
    test_ccd_tall_kinematic_wall();
    test_ccd_bullet_on_either_body();
    test_ccd_budget_preserves_free_motion();
    test_ccd_sync_between_substeps();
    test_ccd_separating_spinning_contact();
    test_ccd_sparse_movers();
    test_ccd_regressions();
}
