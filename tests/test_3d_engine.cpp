#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <iostream>
#include <thread>
#include <vector>

#ifdef BUTTER_PHYSICS2D_INCLUDED
#error "butter3d.h must stay decoupled from physics2d headers"
#endif

using namespace butter::physics3d;

static void test_box_manifold_and_stack() {
    // 1. Direct 4-point box-box manifold check.
    const Box unit{{0.5f, 0.5f, 0.5f}};
    const Manifold m = collide(Shape{unit}, Transform{{0, 0, 0}, Quat::identity()},
                               Shape{unit}, Transform{{0, 0.95f, 0}, Quat::identity()});
    assert(m.count == 4);
    assert(m.normal.y > 0.99f);

    // 2. 5-box vertical 3D stack stability with high_stability() preset.
    World world(World::Config::high_stability());
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).friction(0.6f).build();
    std::vector<Body *> boxes;
    for (int i = 0; i < 5; ++i) {
        boxes.push_back(&world.create_body()
                             .dynamic()
                             .at(0, 0.5f + float(i) * 1.0f, 0)
                             .box(0.5f, 0.5f, 0.5f)
                             .mass(1.0f)
                             .friction(0.6f)
                             .build());
    }
    for (int step = 0; step < 180; ++step)
        world.step(1.0f / 60.0f);

    for (int i = 0; i < 5; ++i) {
        const float expected_y = 0.5f + float(i) * 1.0f;
        assert(std::abs(boxes[i]->transform.position.y - expected_y) < 0.08f);
        assert(std::abs(boxes[i]->transform.position.x) < 0.1f);
        assert(std::abs(boxes[i]->transform.position.z) < 0.1f);
    }
    assert(world.step_statistics().warm_started_points > 0 || world.step_statistics().stationary_steps > 0);
}

static void test_shapes_mesh_and_inertia() {
    // Compound fixture mass & parallel-axis theorem.
    World world;
    Body &compound = world.create_empty_body();
    compound.type = BodyType::Dynamic;
    Fixture f1{};
    f1.shape = Box{{0.5f, 0.5f, 0.5f}};
    f1.local = Transform{{-1.0f, 0.0f, 0.0f}, Quat::identity()};
    f1.material.density = 2.0f;
    Fixture f2{};
    f2.shape = Box{{0.5f, 0.5f, 0.5f}};
    f2.local = Transform{{1.0f, 0.0f, 0.0f}, Quat::identity()};
    f2.material.density = 2.0f;
    world.add_fixture(compound, f1);
    world.add_fixture(compound, f2);
    assert(std::abs(compound.mass - 4.0f) < 1e-4f);
    assert(compound.local_center.length() < 1e-4f);
    // Parallel axis theorem increases Iy and Iz relative to single centered boxes.
    assert(compound.inertia.m[1][1] > compound.inertia.m[0][0]);

    // BVH Mesh flat floor (2 triangles sharing diagonal edge) + rolling sphere (no ghost bounce).
    World mesh_world;
    std::vector<Vec3> verts = {{-10, 0, -10}, {10, 0, -10}, {10, 0, 10}, {-10, 0, 10}};
    std::vector<Mesh::Triangle> tris = {{0, 2, 1}, {0, 3, 2}};
    mesh_world.create_body().static_body().at(0, 0, 0).mesh(verts, tris).friction(0.0f).build();
    Body &ball = mesh_world.create_body()
                     .dynamic()
                     .at(-2.0f, 0.5f, -2.0f)
                     .sphere(0.5f)
                     .velocity(4.0f, 0.0f, 4.0f)
                     .friction(0.0f)
                     .restitution(0.0f)
                     .build();
    for (int i = 0; i < 60; ++i)
        mesh_world.step(1.0f / 60.0f);
    // Ball crosses the internal diagonal cleanly without jumping up.
    assert(ball.transform.position.x > 0.5f);
    assert(std::abs(ball.transform.position.y - 0.5f) < 0.08f);
}

static void test_lifecycle_handles_and_locking() {
    World world;
    Body &a = world.create_body().dynamic().at(0, 2, 0).sphere(0.5f).build();
    Body &b = world.create_body().dynamic().at(3, 2, 0).box(0.5f, 0.5f, 0.5f).build();
    const auto id_a = world.id(a);
    const auto id_b = world.id(b);
    assert(world.alive(id_a) && world.body(id_a) == &a);
    assert(world.alive(id_b) && world.body(id_b) == &b);

    world.destroy_body(a);
    assert(!world.alive(id_a) && world.body(id_a) == nullptr);
    assert(world.alive(id_b) && world.body(id_b) == &b);

    // Slot reuse increments generation so stale id_a stays invalid.
    Body &c = world.create_body().dynamic().at(6, 2, 0).capsule(0.3f, 0.5f).build();
    const auto id_c = world.id(c);
    assert(!world.alive(id_a));
    assert(world.alive(id_c) && world.body(id_c) == &c);

    // Locked check inside query_batch.
    bool threw = false;
    world.query_batch([&](const World::QueryBatch &) {
        assert(world.locked());
        try {
            world.create_empty_body();
        } catch (const std::logic_error &) {
            threw = true;
        }
    });
    assert(threw && !world.locked());
}

static void test_joints_all_types() {
    World world;
    // 1. HingeJoint with motor & angle limit.
    Body &anchor = world.create_body().static_body().at(0, 5, 0).box(0.2f, 0.2f, 0.2f).build();
    Body &arm = world.create_body().dynamic().at(1, 5, 0).box(0.5f, 0.1f, 0.1f).mass(1.0f).build();
    auto &hinge = world.add_hinge_joint_at(anchor, arm, {0, 5, 0}, {0, 0, 1});
    hinge.enable_motor = true;
    hinge.motor_speed = 3.0f;
    hinge.max_motor_torque = 50.0f;
    hinge.enable_limit = true;
    hinge.lower_angle = -0.5f;
    hinge.upper_angle = 0.8f;

    // 2. PrismaticJoint with motor & linear limit.
    Body &rail = world.create_body().static_body().at(5, 5, 0).box(0.2f, 0.2f, 0.2f).build();
    Body &slider = world.create_body().dynamic().at(5, 5, 0).box(0.3f, 0.3f, 0.3f).mass(1.0f).build();
    auto &prism = world.add_prismatic_joint_at(rail, slider, {5, 5, 0}, {1, 0, 0});
    prism.enable_motor = true;
    prism.motor_speed = 2.0f;
    prism.max_motor_force = 40.0f;
    prism.enable_limit = true;
    prism.lower_translation = -0.2f;
    prism.upper_translation = 1.0f;

    // 3. WeldJoint keeps two boxes locked together.
    Body &wa = world.create_body().static_body().at(10, 5, 0).box(0.3f, 0.3f, 0.3f).build();
    Body &wb = world.create_body().dynamic().at(10.6f, 5, 0).box(0.3f, 0.3f, 0.3f).mass(1.0f).build();
    world.add_weld_joint_at(wa, wb, {10.3f, 5, 0});

    // 4. WheelJoint suspension + spin motor.
    Body &chassis = world.create_body().static_body().at(15, 5, 0).box(1, 0.3f, 0.5f).build();
    Body &wheel = world.create_body().dynamic().at(15, 4.2f, 0).sphere(0.4f).mass(1.0f).build();
    auto &wj = world.add_wheel_joint_at(chassis, wheel, {15, 4.2f, 0}, {0, 1, 0});
    wj.hertz = 6.0f;
    wj.damping_ratio = 0.7f;
    wj.enable_motor = true;
    wj.motor_speed = 5.0f;
    wj.max_motor_torque = 20.0f;

    // 5. DistanceJoint + BallSocketJoint.
    Body &p0 = world.create_body().static_body().at(20, 5, 0).sphere(0.2f).build();
    Body &p1 = world.create_body().dynamic().at(21, 5, 0).sphere(0.2f).mass(1.0f).build();
    world.add_distance_joint(p0, p1, 1.0f);

    Body &bs0 = world.create_body().static_body().at(25, 5, 0).sphere(0.2f).build();
    Body &bs1 = world.create_body().dynamic().at(26, 5, 0).sphere(0.2f).mass(1.0f).build();
    world.add_ball_socket_joint_at(bs0, bs1, {25, 5, 0});

    for (int i = 0; i < 90; ++i)
        world.step(1.0f / 60.0f);

    assert(hinge.angle() > 0.2f && hinge.angle() <= 0.95f);
    assert(prism.translation() > 0.3f && prism.translation() <= 1.15f);
    assert((wb.transform.position - Vec3{10.6f, 5.0f, 0.0f}).length() < 0.15f);
    assert(std::abs(wheel.transform.position.x - 15.0f) < 0.1f);
    assert(std::abs((p1.transform.position - p0.transform.position).length() - 1.0f) < 0.1f);
    assert(std::abs((bs1.transform.position - bs0.transform.position).length() - 1.0f) < 0.1f);
}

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

static void test_queries_callbacks_sleep_and_interpolation() {
    World::Config cfg = World::Config::game_default();
    cfg.render_interpolation = true;
    World world(cfg);

    // Convex tetrahedron + box + trigger volume.
    std::vector<Vec3> tetra = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    Body &cv = world.create_body().static_body().at(0, 0, 0).convex(tetra).build();
    Body &box = world.create_body().static_body().at(5, 0, 0).box(1, 1, 1).build();

    // Exact raycast on Convex and Box.
    auto r_cv = world.raycast({-2, 0.2f, 0.2f}, {1, 0, 0}, 10.0f);
    assert(r_cv && r_cv->body_index == cv.slot && std::abs(r_cv->distance - 2.0f) < 0.05f);

    auto r_box = world.raycast({5, 5, 0}, {0, -1, 0}, 10.0f);
    assert(r_box && r_box->body_index == box.slot && std::abs(r_box->distance - 4.0f) < 0.05f);

    // ShapeCast & ClosestPoint & Overlap & QueryBatch.
    auto sc = world.shape_cast(Shape{Sphere{0.5f}}, Transform{{5, 4, 0}, Quat::identity()}, {0, -5, 0});
    assert(sc && sc->body_index == box.slot && sc->fraction > 0.4f && sc->fraction < 0.6f);

    auto cp = world.closest_point({5, 3, 0}, 10.0f);
    assert(cp && cp->body_index == box.slot && std::abs(cp->distance - 2.0f) < 0.05f);

    auto ov = world.overlap_shape(Shape{Sphere{0.5f}}, Transform{{5.8f, 0, 0}, Quat::identity()});
    assert(ov.size() == 1 && ov[0] == &box);

    // Pre-solve one-way disable + Post-solve impulse + Trigger enter/exit + Sleep + SampleTransform.
    World w2(cfg);
    w2.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    Body &trig = w2.create_body().static_body().at(0, 1.5f, 0).box(2, 0.5f, 2).trigger(true).build();
    (void)trig;
    int trig_enters = 0, trig_exits = 0, post_count = 0;
    w2.on_trigger = [&](Body &, Body &, bool enter) {
        if (enter) ++trig_enters;
        else ++trig_exits;
    };
    w2.on_post_solve = [&](const World::PostSolveContact &ps) {
        if (ps.normal_impulse > 0.0f) ++post_count;
    };

    Body &drop = w2.create_body().dynamic().at(0, 2.5f, 0).sphere(0.4f).mass(1.0f).build();
    for (int i = 0; i < 120; ++i)
        w2.step(1.0f / 60.0f);

    assert(trig_enters >= 1 && trig_exits >= 1);
    assert(post_count > 0);
    // Rendering interpolation check.
    const Transform mid = w2.sample_transform(drop, 0.5f);
    assert(std::isfinite(mid.position.y));
    // Eventually sleeps and hits stationary fast path.
    for (int i = 0; i < 120; ++i)
        w2.step(1.0f / 60.0f);
    assert(drop.sleeping);
    assert(w2.step_statistics().stationary_steps > 0);
}

static void test_parallel_and_simd_throughput() {
    World::Config cfg = World::Config::high_throughput();
    cfg.parallel_for = [](std::size_t count, const std::function<void(std::size_t)> &fn) {
        std::vector<std::thread> threads;
        threads.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            threads.emplace_back([&, i]() { fn(i); });
        for (auto &t : threads) t.join();
    };
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(100, 0.5f, 100).build();

    // 4 separated islands, each a 2-box stack.
    for (int island = 0; island < 4; ++island) {
        const float x = float(island) * 6.0f;
        world.create_body().dynamic().at(x, 0.5f, 0).box(0.5f, 0.5f, 0.5f).build();
        world.create_body().dynamic().at(x, 1.5f, 0).box(0.5f, 0.5f, 0.5f).build();
    }
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(world.step_statistics().solver_islands >= 4);
}

static void test_review_regressions_3d() {
    // 1. CCD hit on one body must NOT stall unrelated moving bodies (bullets_only=false).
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

    // 2. Trigger wall must NOT block a fast CCD sphere.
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

    // 3. CCD uses actual fixture shape + composed local offset (not body origin).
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

    // 4. External force applies across ALL substeps of a step(dt) call.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.substeps = 4;
        World w(cfg);
        Body &b = w.create_body().dynamic().at(0, 0, 0).sphere(0.5f).mass(1.0f).damping(0, 0).build();
        b.apply_force({4.0f, 0.0f, 0.0f});
        w.step(1.0f);
        assert(std::abs(b.velocity.x - 4.0f) < 1e-3f);
    }

    // 5. set_shape refreshes broadphase proxies immediately for queries.
    {
        World w;
        Body &s = w.create_body().static_body().at(0, 0, 0).sphere(1.0f).build();
        assert(w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}}).empty());
        s.set_shape(Sphere{5.0f});
        const auto hits = w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}});
        assert(hits.size() == 1 && hits[0] == &s);
    }

    // 6. Full elastic 3D CCD collision bounces off wall instead of stalling.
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

    // 7. 3D CCD calls on_pre_solve and lets disabled contacts pass through.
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

    // 8. Forces applied inside on_post_solve persist into the next step.
    {
        World::Config cfg;
        cfg.gravity = {0, -9.81f, 0};
        World w(cfg);
        w.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
        w.create_body().dynamic().at(0, 0.45f, 0).sphere(0.5f).mass(1.0f).build();
        Body &target = w.create_body().dynamic().at(10, 5, 0).sphere(0.5f).mass(1.0f)
                           .gravity_enabled(false).damping(0, 0).build();
        bool applied = false;
        w.on_post_solve = [&](const World::PostSolveContact &) {
            if (!applied) {
                target.apply_force({4.0f, 0.0f, 0.0f});
                applied = true;
            }
        };
        w.step(1.0f / 60.0f);
        assert(applied);
        w.step(1.0f / 60.0f);
        assert(target.velocity.x > 0.05f);
    }

    // 9. Mesh vertex edit + build_acceleration() invalidates broadphase proxy.
    {
        World w;
        std::vector<Vec3> verts = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
        std::vector<Mesh::Triangle> tris = {{0, 1, 2}};
        Body &m = w.create_body().static_body().at(0, 0, 0).mesh(verts, tris).build();
        assert(w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}}).empty());
        auto &mesh = std::get<Mesh>(m.shape);
        mesh.vertices[1].x = 5.0f;
        mesh.build_acceleration();
        const auto hits = w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}});
        assert(hits.size() == 1 && hits[0] == &m);
    }

    // 10. Equal-mass dynamic-vs-dynamic CCD integrates both bodies with exact TOI + remaining time.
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

    // 11. Sleeping dynamic target wakes and participates with its real mass in CCD.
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

    // 12. Co-moving lateral velocity on central frictionless CCD collision produces zero spin.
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

    // 13. Multi-bounce CCD between two walls at x=0 and x=2 in a single 1/60s step.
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

    // 14. Two bullets simultaneously hitting the same kinematic wall BOTH bounce (neither tunnels).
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

    // 15. Crossing high-speed trajectories under broadphase collide at origin and exchange velocities.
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

    // 16. 9 balls simultaneously hitting a wall at x=2 with max_substeps=8 ALL bounce (batched TOI).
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

    // 17. Body stops mid-frame at x=1.6 after hitting B, then C hits A from side (broadphase ON == OFF).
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

    // 18. Fast moving kinematic wall sweeps into stationary dynamic bullet sphere at x=0.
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

int main() {
    test_box_manifold_and_stack();
    test_shapes_mesh_and_inertia();
    test_lifecycle_handles_and_locking();
    test_joints_all_types();
    test_ccd_no_tunneling();
    test_queries_callbacks_sleep_and_interpolation();
    test_parallel_and_simd_throughput();
    test_review_regressions_3d();
    test_ccd_tall_kinematic_wall();
    test_ccd_bullet_on_either_body();
    test_ccd_budget_preserves_free_motion();
    test_ccd_sync_between_substeps();
    test_ccd_separating_spinning_contact();
    test_ccd_sparse_movers();
    std::cout << "All 3D physics engine tests passed!\n";
    return 0;
}
