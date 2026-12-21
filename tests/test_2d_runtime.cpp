#include <butter/physics2d/butter2d.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace butter::physics2d;
static void check(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}

static void queries() {
    World world;
    for (int i = 0; i < 100; ++i)
        world.create_body().static_body().at(5 + float(i) * 3, 0).box(.5f, .5f).build();
    const auto before = world.step_statistics().query_sync_scans;
    world.query_batch([&](const auto &batch) {
        for (int i = 0; i < 100; ++i) {
            auto hit = batch.raycast({0, 0}, {1, 0}, 1000);
            check(hit && hit->body_index == 0 && hit->distance == 4.5f, "batch ray missed nearest body");
            check(batch.query_aabb({{4, -1}, {6, 1}}).size() == 1, "batch AABB disagrees");
        }
        bool locked = false;
        try { world.create_body().build(); } catch (const std::logic_error &) { locked = true; }
        check(locked, "query batch allowed structural mutation");
    });
    check(world.step_statistics().query_sync_scans == before + 1, "batch scanned world per query");
    auto bodies = world.query_aabb({{4, -1}, {6, 1}});
    bodies[0]->transform.position.x = 2;
    check(world.raycast({0, 0}, {1, 0})->distance == 1.5f, "ordinary query lost direct-write compatibility");
    try { world.query_batch([](const auto &) { throw std::runtime_error("test"); }); }
    catch (const std::runtime_error &) {}
    check(!world.locked(), "throwing batch left world locked");

    DynamicTree tree;
    for (unsigned i = 0; i < 100; ++i)
        tree.create_proxy({{5 + float(i) * 3, -1}, {6 + float(i) * 3, 1}}, i, 0);
    int visited = 0;
    tree.raycast_clipped({0, 0}, {1, 0}, 1000, [&](unsigned, float distance) {
        ++visited;
        return distance;
    });
    check(visited == 1, "closest ray hit did not prune distant tree branches");
}

static void filters() {
    World::Config cfg;
    cfg.gravity = {};
    World world(cfg);
    auto &a = world.create_empty_body();
    auto &b = world.create_empty_body();
    b.transform.position.x = .8f;
    Fixture definition;
    definition.shape = Circle{.5f};
    world.add_fixture(a, definition);
    world.add_fixture(b, definition);
    auto &joint = world.add_distance_joint(a, b, .8f);
    joint.collide_connected = false;
    int enters = 0, exits = 0;
    world.on_contact = [&](Fixture &, Fixture &, bool enter) { enter ? ++enters : ++exits; };
    world.step();
    check(enters == 0, "joint exclusion ignored");
    joint.collide_connected = true;
    world.step();
    check(enters == 1, "public joint filter edit not observed");
    joint.collide_connected = false;
    world.step();
    check(exits == 1, "joint filter edit did not remove contact");
}

static void solver_paths() {
    World::Config base, fast;
    base.cache_solver_islands = base.buffered_velocities = false;
    base.ccd.tight_fixture_bounds = false;
    fast.detailed_profiling = true;
    int dispatched = 0;
    fast.parallel_for = [&](std::size_t count, const std::function<void(std::size_t)> &work) {
        ++dispatched;
        std::vector<std::thread> workers;
        for (std::size_t t = 0; t < std::min<std::size_t>(count, 3); ++t)
            workers.emplace_back([&, t] { for (std::size_t i = t; i < count; i += 3) work(i); });
        for (auto &worker : workers) worker.join();
    };
    World reference(base), optimized(fast);
    auto setup = [](World &world) {
        world.create_body().static_body().at(0, -.5f).box(100, .5f).build();
        std::vector<Body *> bodies;
        for (int column = 0; column < 4; ++column)
            for (int row = 0; row < 5; ++row)
                bodies.push_back(&world.create_body().at(float(column) * 5, .5f + row * 1.01f)
                    .box(.5f, .5f).build());
        // Keep an iterative island alongside the directly solved columns,
        // so this exercises the parallel dispatch and both writeback paths.
        bodies.push_back(&world.create_body().at(-5, .5f).circle(.5f).restitution(0).build());
        return bodies;
    };
    const auto a = setup(reference), b = setup(optimized);
    std::size_t reuses = 0;
    for (int frame = 0; frame < 180; ++frame) {
        for (auto *body : a) body->wake();
        for (auto *body : b) body->wake();
        reference.step(); optimized.step();
        reuses += optimized.step_statistics().solver_island_reuses;
        for (std::size_t i = 0; i < a.size(); ++i) {
            check((a[i]->transform.position - b[i]->transform.position).length() < 1e-5f,
                  "optimized solver changed position");
            check((a[i]->velocity - b[i]->velocity).length() < 1e-5f,
                  "optimized solver changed velocity");
            check(std::abs(a[i]->transform.angle - b[i]->transform.angle) < 1e-5f &&
                  std::abs(a[i]->angular_velocity - b[i]->angular_velocity) < 1e-5f,
                  "optimized solver changed angular motion");
        }
    }
    check(dispatched > 0 && reuses > 0, "optimized paths were not exercised");
    check(reference.step_statistics().narrow_ms == 0, "disabled detailed clock still ran");
}

static void swept_envelopes() {
    for (const Shape &shape : {Shape{Box{{2, .1f}}}, Shape{Circle{.5f}}, Shape{Capsule{.2f, 1}}})
        for (float angle : {0.0f, .03f, 1.0f, 7.0f, -7.0f}) {
            ShapeSweep sweep{{{1, 2}, .2f}, {{-2, 3}, .2f + angle}, {{3, -1}, .6f}};
            const auto envelope = ccd_detail::tight_swept_bounds(shape, sweep, .0001f);
            for (int sample = 0; sample <= 100; ++sample)
                check(contains(envelope, compute_aabb(shape, sweep.at(float(sample) / 100))),
                      "CCD envelope failed to contain a rotated offset fixture");
        }
}

static void soft_contacts() {
    float previous = 0;
    for (float mass : {1.0f, 100.0f}) {
        World::Config cfg;
        cfg.contact_hertz = 20;
        cfg.substeps = 4;
        World world(cfg);
        world.create_body().static_body().at(0, -.5f).box(10, .5f).build();
        auto &b = world.create_body().at(0, 2).circle(.5f).mass(mass).build();
        for (int frame = 0; frame < 360; ++frame) {
            b.wake();
            world.step();
            check(std::isfinite(b.transform.position.y) && b.transform.position.y >= .45f,
                  "soft contact failed to support load");
        }
        check(std::abs(b.transform.position.y - .5f) < .02f && std::abs(b.velocity.y) < .05f,
              "soft contact failed to settle");
        if (previous != 0)
            check(std::abs(previous - b.transform.position.y) < .001f,
                  "softness changed with absolute body mass");
        previous = b.transform.position.y;
    }
}

static void simd_contacts() {
    World::Config cfg;
    cfg.simd_contacts = true;
    World scalar, packets(cfg);
    std::vector<Body *> a, b;
    auto populate = [](World &world, std::vector<Body *> &bodies) {
        world.create_body().static_body().at(0, -.5f).box(100, .5f).build();
        for (int i = 0; i < 12; ++i)
            bodies.push_back(&world.create_body().at(float(i) * 3, .5f).circle(.5f)
                .velocity(.1f, 0).friction(.5f).build());
    };
    populate(scalar, a); populate(packets, b);
    std::size_t count = 0;
    for (int frame = 0; frame < 120; ++frame) {
        for (auto *p : a) p->wake();
        for (auto *p : b) p->wake();
        scalar.step(); packets.step();
        count += packets.step_statistics().simd_packets;
        for (std::size_t i=0; i<a.size(); ++i) {
            check((a[i]->transform.position-b[i]->transform.position).length() < 1e-5f,
                  "SIMD packet changed independent body position");
            check((a[i]->velocity-b[i]->velocity).length() < 1e-5f &&
                  std::abs(a[i]->angular_velocity-b[i]->angular_velocity) < 1e-5f,
                  "SIMD packet changed contact response");
        }
    }
    check(count > 0, "SIMD regression never dispatched a packet");
}

static void translated_contacts() {
    World::Config cfg;
    cfg.solver_iterations = 2;
    World reference(cfg);
    cfg.translated_box_contacts = true;
    World optimized(cfg);
    auto setup = [](World &w) {
        w.create_body().static_body().at(0, -.5f).box(20, .5f).build();
        std::vector<Body *> bodies;
        for (int i = 0; i < 8; ++i) {
            auto &b = w.create_body().at(0, .5f + i).box(.5f, .5f).build();
            b.fixed_rotation = true;
            bodies.push_back(&b);
        }
        return bodies;
    };
    const auto a = setup(reference), b = setup(optimized);
    std::size_t updates = 0;
    for (int frame = 0; frame < 180; ++frame) {
        for (auto *p : a) p->wake();
        for (auto *p : b) p->wake();
        if (frame == 100) {
            a.back()->transform.angle = b.back()->transform.angle = .02f;
        }
        reference.step(); optimized.step();
        updates += optimized.step_statistics().translated_manifolds;
        for (std::size_t i = 0; i < a.size(); ++i)
            check((a[i]->transform.position - b[i]->transform.position).length() < 2e-4f,
                  "local-anchor translation changed supported box motion");
    }
    check(updates > 0, "translated-contact regression did not reuse anchors");
}

static void strict_controlled_writes() {
    World::Config ref_cfg, strict_cfg;
    strict_cfg.track_direct_field_writes = false;
    World reference(ref_cfg), strict_world(strict_cfg);
    auto populate = [](World &w) {
        w.create_body().static_body().at(0, -.5f).box(50, .5f).build();
        std::vector<Body *> bodies;
        for (int i = 0; i < 6; ++i)
            bodies.push_back(&w.create_body().at(float(i) * 2.5f, 1.0f + float(i) * .2f)
                                  .box(.5f, .5f).friction(.6f).build());
        return bodies;
    };
    auto a = populate(reference);
    auto b = populate(strict_world);
    for (int frame = 0; frame < 90; ++frame) {
        if (frame == 30) {
            a[0]->set_position({0.25f, 3.0f});
            b[0]->set_position({0.25f, 3.0f});
            a[1]->set_angle(0.4f);
            b[1]->set_angle(0.4f);
        }
        reference.step();
        strict_world.step();
        for (std::size_t i = 0; i < a.size(); ++i) {
            check((a[i]->transform.position - b[i]->transform.position).length() < 1e-5f,
                  "strict mutation mode diverged in position");
            check(std::abs(a[i]->transform.angle - b[i]->transform.angle) < 1e-5f,
                  "strict mutation mode diverged in angle");
        }
    }
    // Verify moving a World preserves MutationLog pointers cleanly.
    World moved = std::move(strict_world);
    b[0]->set_position({5.0f, 5.0f});
    moved.step();
    check(std::abs(b[0]->transform.position.x - 5.0f) < 1e-4f,
          "moved strict world lost setter tracking");
}

static void block_packet_complementarity() {
    solver_detail::NormalBlock matrix;
    matrix.k00.fill(2);
    matrix.k11.fill(2);
    matrix.k01.fill(1);
    matrix.inv00.fill(.5f);
    matrix.inv11.fill(.5f);
    matrix.inv_det.fill(1.0f / 3);
    solver_detail::Lanes a{1, 1, 1, 1}, b{2, 2, 2, 2};
    // Subtract K * (1,2) from four different right-hand sides. The
    // solutions support both points, only the first, only the second, or none.
    solver_detail::Lanes rhs0{-1,-2,-5,-6}, rhs1{-2,-6,-1,-8};
    const auto solution = solver_detail::two_point_normal_packet(matrix, a, b, rhs0, rhs1);
    check(solution.solved == solver_detail::packet_mask && solution.first == solver_detail::Lanes{1,1,0,0} &&
          solution.second == solver_detail::Lanes{1,0,2,0}, "two-point packet LCP active sets");
    matrix.inv_det[1] = 0;
    const auto singular = solver_detail::two_point_normal_packet(matrix, a, b, rhs0, rhs1);
    check(singular.solved == (solver_detail::packet_mask ^ 2u), "singular lane must fall back independently");
}

static void packet_and_iteration_options() {
    auto run = [](World::Config cfg, std::size_t &packets, std::size_t &saved) {
        World world(cfg);
        world.create_body().static_body().at(0,-.5f).box(80,.5f).friction(.63f).build();
        std::vector<Body *> boxes;
        for (int i = 0; i < 9; ++i) {
            auto &box = world.create_body().at(3.0f*i,.5f).box(.5f,.5f)
                .velocity(.4f,0).friction(.37f).restitution(0).build();
            // One singular two-point block shares a packet with regular
            // faces. Its scalar solve must see and return this sweep's impulses.
            box.fixed_rotation = i == 1;
            boxes.push_back(&box);
        }
        for (int frame = 0; frame < 80; ++frame) {
            for (auto *box : boxes) box->wake();
            // Change the point count of a live contact in just one lane.
            if (frame == 20) boxes[2]->angular_velocity = 2;
            world.step();
            if (frame == 10)
                check(world.step_statistics().warm_started_points > 0, "packet impulses lost between steps");
            packets += world.step_statistics().simd_packets;
            saved += world.step_statistics().velocity_constraint_visits_saved;
        }
        std::vector<Transform> poses;
        for (auto *box : boxes) poses.push_back(box->transform);
        return poses;
    };
    std::size_t packets = 0, saved = 0;
    const auto reference = run({}, packets, saved);
    for (int mode = 0; mode < 4; ++mode) {
        World::Config cfg;
        cfg.simd_contacts = mode == 0;
        cfg.graph_colored_simd = mode != 0;
        cfg.compact_packet_friction = mode >= 2;
        cfg.prioritize_contacts = mode == 2;
        cfg.velocity_tolerance = mode == 2 ? .0001f : 0;
        packets = saved = 0;
        const auto result = run(cfg, packets, saved);
        check(packets > 0, "independent box faces never dispatched in packets");
        check(mode == 2 ? saved > 0 : saved == 0, "adaptive sweeps did not follow tolerance");
        const float tolerance = mode >= 2 ? .002f : 1e-5f;
        for (std::size_t i = 0; i < result.size(); ++i)
            check((result[i].position-reference[i].position).length() < tolerance &&
                  std::abs(result[i].angle-reference[i].angle) < tolerance, "packet trajectory drift");
    }
}
static void mixed_wave_topology() {
    for (int singles = 1; singles < int(solver_detail::packet_width); ++singles) {
        World::Config cfg;
        cfg.graph_colored_simd = true;
        World scalar, packed(cfg);
        auto populate = [&](World &w) {
            w.create_body().static_body().at(0,-.5f).box(30,.5f).build();
            std::vector<Body *> bodies;
            for (int i = 0; i < int(solver_detail::packet_width); ++i) {
                auto b = w.create_body().at(2.0f*i,.5f).velocity(.3f,0).restitution(0);
                if (i < singles) b.circle(.5f); else b.box(.5f,.5f);
                bodies.push_back(&b.build());
            }
            return bodies;
        };
        auto a = populate(scalar), b = populate(packed);
        std::size_t mixed = 0, reused_edges = 0;
        for (int frame = 0; frame < 16; ++frame) {
            if (frame == 6) {
                scalar.destroy_body(*a[1]); packed.destroy_body(*b[1]);
                a.erase(a.begin()+1); b.erase(b.begin()+1);
            }
            if (frame == 9) {
                a.push_back(&scalar.create_body().at(20,.5f).box(.5f,.5f).build());
                b.push_back(&packed.create_body().at(20,.5f).box(.5f,.5f).build());
            }
            scalar.step(); packed.step();
            mixed += packed.step_statistics().mixed_packets;
            reused_edges += packed.step_statistics().color_edges_reused;
            for (std::size_t i=0; i<a.size(); ++i)
                check((a[i]->velocity-b[i]->velocity).length() < 1e-5f &&
                      std::abs(a[i]->angular_velocity-b[i]->angular_velocity) < 1e-5f &&
                      (a[i]->transform.position-b[i]->transform.position).length() < 1e-5f,
                      "mixed packet changed scalar contact response after slot reuse");
        }
        check(mixed > 0 && reused_edges > 0, "mixed tails or incremental wave update never ran");
    }
}
// One connected island with many independent contacts per level. Dependency
// waves may change the visit order only for contacts with disjoint writes.
static void connected_packet_waves() {
    World::Config cfg;
    cfg.graph_colored_simd = true;
    cfg.parallel_for = [](std::size_t n, const std::function<void(std::size_t)> &work) {
        for (std::size_t i = 0; i < n; ++i) work(i);
    };
    World colored(cfg), scalar;
    auto populate = [](World &w) {
        std::vector<Body *> bodies;
        w.create_body().static_body().at(0,-.5f).box(20,.5f).build();
        for (int i = 0; i < 12; ++i)
            bodies.push_back(&w.create_body().at(float(i)-5.5f,.5f).box(.41f,.5f).build());
        bodies.push_back(&w.create_body().at(0,1.5f).box(6,.5f).mass(10).build());
        return bodies;
    };
    const auto a = populate(scalar), b = populate(colored);
    std::size_t packets = 0;
    for (int frame = 0; frame < 12; ++frame) {
        scalar.step();
        colored.step();
        check(colored.step_statistics().solver_islands == 1, "packet test split into islands");
        packets += colored.step_statistics().simd_packets;
        for (std::size_t i = 0; i < a.size(); ++i) {
            check((a[i]->velocity-b[i]->velocity).length() < 1e-5f &&
                  std::abs(a[i]->angular_velocity-b[i]->angular_velocity) < 1e-5f,
                  "single-step packets reordered dependent constraints");
        }
    }
    check(packets > 0, "connected single-step island used no packets");
}
static void parallel_packet_tails() {
    World::Config cfg;
    cfg.graph_colored_simd = true;
    cfg.prioritize_contacts = true;
    cfg.velocity_tolerance = .0001f;
    World serial(cfg);
    int dispatches = 0;
    cfg.parallel_for = [&](std::size_t count, const std::function<void(std::size_t)> &work) {
        ++dispatches;
        std::thread worker([&] { for (std::size_t i = 1; i < count; i += 2) work(i); });
        for (std::size_t i = 0; i < count; i += 2) work(i);
        worker.join();
    };
    World parallel(cfg);
    auto populate = [](World &w) {
        std::vector<Body *> bodies;
        w.create_body().static_body().at(0, -.5f).box(180,.5f).build();
        for (int i = 0; i < 73; ++i)
            bodies.push_back(&w.create_body().at(2.0f*i,.5f).box(.5f,.5f)
                .velocity(.1f,0).build());
        return bodies;
    };
    const auto a = populate(serial), b = populate(parallel);
    for (int step = 0; step < 8; ++step) {
        serial.step();
        parallel.step();
        for (std::size_t i = 0; i < a.size(); ++i)
            check(a[i]->velocity == b[i]->velocity &&
                  a[i]->angular_velocity == b[i]->angular_velocity &&
                  a[i]->transform.position == b[i]->transform.position, "parallel packet tail mismatch");
    }
    check(dispatches > 0, "parallel packet tail regression did not dispatch");
}
static void graph_colored_simd_stacks() {
    World::Config cfg;
    cfg.graph_colored_simd = true;
    int parallel_calls = 0;
    cfg.parallel_for = [&](std::size_t count, const std::function<void(std::size_t)> &work) {
        ++parallel_calls;
        for (std::size_t i = 0; i < count; ++i)
            work(i);
    };
    World world(cfg);
    world.create_body().static_body().at(0, -.5f).box(100, .5f).build();
    std::vector<Body *> boxes;
    for (int col = 0; col < int(solver_detail::packet_width) + 2; ++col)
        for (int row = 0; row < 5; ++row)
            boxes.push_back(&world.create_body().at(float(col) * 2.0f, .5f + float(row) * 1.01f)
                                 .box(.5f, .5f).friction(.6f).build());
    std::size_t total_packets = 0, total_waves = 0;
    for (int frame = 0; frame < 180; ++frame) {
        for (auto *b : boxes)
            b->wake();
        world.step();
        total_packets += world.step_statistics().simd_packets;
        total_waves += world.step_statistics().color_waves;
    }
    check(total_waves > 0 && total_packets > 0, "graph-colored SIMD never dispatched packets");
    for (auto *b : boxes)
        check(std::isfinite(b->transform.position.y) && b->transform.position.y >= 0.45f,
              "graph-colored SIMD stack sank through the floor");

    // Monolithic 20-box stack at substeps=1 must keep sequential Gauss-Seidel
    // convergence (matching default quality and sleeping cleanly in natural mode).
    {
        World::Config mono_cfg;
        mono_cfg.graph_colored_simd = true;
        World mono(mono_cfg);
        mono.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).restitution(0).build();
        std::vector<Body *> col;
        for (int i = 0; i < 20; ++i) {
            auto &b = mono.create_body().at(0, .5f + float(i) * 1.01f)
                          .box(.5f, .5f).friction(.6f).restitution(0).build();
            b.linear_damping = b.angular_damping = 0;
            col.push_back(&b);
        }
        for (int f = 0; f < 360; ++f)
            mono.step(1.0f / 60.0f);
        int asleep = 0;
        for (auto *b : col)
            asleep += b->sleeping ? 1 : 0;
        const float top_err = std::abs(19.5f - col.back()->transform.position.y);
        check(top_err < 0.25f && asleep == 20,
              "graph_colored_simd degraded or prevented sleeping on a monolithic substeps=1 stack");
    }

    // With substeps > 1 and soft contacts, intra-island coloring activates on a
    // monolithic stack and stays convergent.
    {
        World::Config soft_cfg;
        soft_cfg.graph_colored_simd = true;
        soft_cfg.solver_iterations = 4;
        soft_cfg.substeps = 4;
        soft_cfg.contact_hertz = 30.0f;
        World mono(soft_cfg);
        mono.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).restitution(0).build();
        std::vector<Body *> col;
        for (int i = 0; i < 20; ++i)
            col.push_back(&mono.create_body().at(0, .5f + float(i) * 1.01f)
                               .box(.5f, .5f).friction(.6f).restitution(0).build());
        std::size_t waves = 0, packets = 0;
        for (int f = 0; f < 180; ++f) {
            for (auto *b : col) b->wake();
            mono.step(1.0f / 60.0f);
            waves += mono.step_statistics().color_waves;
            packets += mono.step_statistics().simd_packets;
        }
        check(waves > 0 && packets > 0, "intra-island coloring did not activate under soft substeps");
        check(std::abs(19.5f - col.back()->transform.position.y) < 0.35f,
              "intra-island colored soft substeps failed to hold 20-box stack");
    }
}

static void lightweight_substeps_quality() {
    // 1. 20-box stack with lightweight substeps
    {
        World::Config cfg;
        cfg.solver_iterations = 4;
        cfg.substeps = 4;
        cfg.lightweight_substeps = true;
        World world(cfg);
        world.create_body().static_body().at(0, -.05f).box(40, .05f).friction(.6f).build();
        std::vector<Body *> boxes;
        for (int i = 0; i < 20; ++i)
            boxes.push_back(&world.create_body().at(0, .5f + float(i) * 1.01f)
                                 .box(.5f, .5f).friction(.6f).restitution(0).build());
        for (int frame = 0; frame < 360; ++frame) {
            for (auto *b : boxes) b->wake();
            world.step();
        }
        check(std::abs(boxes.back()->transform.position.y - 19.5f) < 0.25f,
              "lightweight substeps failed to hold 20-box column");
        check(std::abs(world.simulation_time() - 360.0 / 60.0) < 1e-4,
              "lightweight substeps broke simulation clock");
    }
    // 2. 50:1 mass ratio with lightweight substeps
    {
        World::Config cfg;
        cfg.solver_iterations = 4;
        cfg.substeps = 4;
        cfg.lightweight_substeps = true;
        World world(cfg);
        world.create_body().static_body().at(0, -.05f).box(40, .05f).friction(.6f).build();
        std::vector<Body *> bodies;
        for (int i = 0; i < 10; ++i)
            bodies.push_back(&world.create_body().at(0, .5f + float(i) * 1.01f)
                                  .box(.5f, .5f).mass(1.0f).friction(.6f).restitution(0).build());
        auto &heavy = world.create_body().at(0, 10.5f + 10.0f * .01f)
                          .box(.5f, .5f).mass(50.0f).friction(.6f).restitution(0).build();
        for (int frame = 0; frame < 360; ++frame) {
            for (auto *b : bodies) b->wake();
            heavy.wake();
            world.step();
        }
        check(std::abs(heavy.transform.position.y - 10.5f) < 0.25f,
              "lightweight substeps failed to hold 50:1 mass ratio");
    }
    // 3. Fast bullet vs thin wall still invokes CCD
    {
        World::Config cfg;
        cfg.gravity = {};
        cfg.solver_iterations = 4;
        cfg.substeps = 4;
        cfg.lightweight_substeps = true;
        World world(cfg);
        world.create_body().static_body().at(0, 0).box(.05f, 10).build();
        auto &bullet = world.create_body().at(-5, 0).box(.1f, .1f)
                           .velocity(100, 0).bullet(true).restitution(0).build();
        bullet.linear_damping = 0;
        for (int frame = 0; frame < 10; ++frame)
            world.step();
        check(bullet.transform.position.x < 0.0f,
              "lightweight substeps let a bullet tunnel through a thin wall");
    }
    // 4. Independent position_iterations control
    {
        auto step_pos = [](int pos_iters) {
            World::Config cfg;
            cfg.gravity = {};
            cfg.solver_iterations = 8;
            cfg.position_iterations = pos_iters;
            World world(cfg);
            world.create_body().static_body().at(0, -.5f).box(40, .5f).build();
            auto &ball = world.create_body().at(0, .4f).circle(.5f).build();
            world.step();
            return ball.transform.position.y;
        };
        const float y1 = step_pos(1);
        const float y4 = step_pos(4);
        check(y1 > 0.4f && y4 > y1,
              "independent position_iterations did not decouple position sweeps from solver_iterations");
    }
}

// A thin rod spinning about a nearly stationary centre: its origin barely
// moves, so a linear-only fast-mover test never hands it to the continuous
// pass, and its tips sweep straight through a wall the discrete phase has
// not seen yet. The swept-extent test has to include the arc the outline
// covers, or this exact shape tunnels.
static void lightweight_angular_sweep_gate() {
    World::Config cfg;
    cfg.solver_iterations = 4;
    cfg.substeps = 4;
    cfg.lightweight_substeps = true;
    World world(cfg);
    // A 1 cm thin wall the rod's tip must not pass through undiscovered.
    world.create_body().static_body().at(0, 1.5f).box(0.5f, 0.01f).build();
    auto &rod = world.create_body()
                    .at(0, 0)
                    .box(2.0f, 0.02f)
                    .mass(1.0f)
                    .angular_velocity(60.0f) // tip sweep ~0.5 m per substep
                    .friction(0)
                    .restitution(0)
                    .build();
    rod.linear_damping = rod.angular_damping = 0;
    std::size_t impacts = 0;
    for (int frame = 0; frame < 30; ++frame) {
        rod.wake();
        world.step();
        impacts += world.ccd_statistics().impacts;
    }
    check(impacts > 0,
          "lightweight fast-mover gate missed a spinning rod sweeping a thin wall");
}

// Bodies that start *separated* and meet their partner at ordinary speeds.
// The lightweight path re-files and re-pairs the frame's own movers per
// substep; when that update skipped the fat-neighbour refresh, a mover
// approaching a new partner was never discovered: its pose was already
// snapshotted by the re-file, so the next frame's registry scan read it as
// unmoved and the frame-start build retained a frozen contact set forever.
// Boxes fell through the floor and drifted through walls, in every mode
// combination. The frozen topology also kept a separated pair's contact
// alive, which the teleport check catches from the other side.
static void lightweight_separated_contacts() {
    auto config = [](float hz, bool track) {
        World::Config cfg;
        cfg.solver_iterations = 4;
        cfg.substeps = 4;
        cfg.lightweight_substeps = true;
        cfg.contact_hertz = hz;
        cfg.track_direct_field_writes = track;
        return cfg;
    };
    for (float hz : {0.0f, 30.0f}) {
        for (bool track : {false, true}) {
            // 1. A box dropped from height lands on the floor.
            {
                World world(config(hz, track));
                world.create_body().static_body().at(0, -.05f).box(40, .05f).friction(.6f).build();
                auto &box = world.create_body().at(0, 5).box(.5f, .5f)
                                .friction(.6f).restitution(0).build();
                for (int frame = 0; frame < 240; ++frame) {
                    box.wake();
                    world.step();
                    check(box.transform.position.y > 0.05f,
                          "lightweight substeps let a dropped box tunnel through the floor");
                }
                check(box.transform.position.y > 0.3f && box.transform.position.y < 0.8f,
                      "lightweight substeps did not settle a dropped box on the floor");
            }
            // 2. A box drifting sideways stops against a wall.
            {
                World::Config cfg = config(hz, track);
                cfg.gravity = {};
                World world(cfg);
                world.create_body().static_body().at(5, 0).box(.5f, 10).build();
                auto &box = world.create_body().at(-2, 0).box(.5f, .5f)
                                .velocity(5, 0).friction(.6f).restitution(0).build();
                for (int frame = 0; frame < 150; ++frame) {
                    box.wake();
                    world.step();
                    check(box.transform.position.x < 4.6f,
                          "lightweight substeps let a drifting box tunnel through a wall");
                }
                check(std::abs(box.transform.position.x - 4.0f) < 0.35f,
                      "lightweight substeps did not stop a drifting box against the wall");
            }
            // 3. Two boxes approaching head-on meet instead of passing through.
            {
                World::Config cfg = config(hz, track);
                cfg.gravity = {};
                World world(cfg);
                auto &left = world.create_body().at(-3, 0).box(.5f, .5f)
                                 .velocity(2, 0).friction(.6f).restitution(0).build();
                auto &right = world.create_body().at(3, 0).box(.5f, .5f)
                                  .velocity(-2, 0).friction(.6f).restitution(0).build();
                for (int frame = 0; frame < 240; ++frame) {
                    left.wake();
                    right.wake();
                    world.step();
                    check(left.transform.position.x < right.transform.position.x,
                          "lightweight substeps let two boxes pass through each other");
                }
                const float gap = right.transform.position.x - left.transform.position.x;
                check(gap > 0.85f && gap < 1.3f,
                      "lightweight substeps did not rest two head-on boxes against each other");
            }
            // 4. A contact has to leave when its pair separates: rest a box on
            //    the floor, teleport it up, and it has to fall again. A frozen
            //    retained contact keeps it hovering mid-air.
            {
                World world(config(hz, track));
                world.create_body().static_body().at(0, -.05f).box(40, .05f).friction(.6f).build();
                auto &box = world.create_body().at(0, 5).box(.5f, .5f)
                                .friction(.6f).restitution(0).build();
                for (int frame = 0; frame < 240; ++frame) {
                    box.wake();
                    world.step();
                }
                check(box.transform.position.y < 0.8f,
                      "lightweight box never landed before teleport");
                box.set_position({0, 5});
                for (int frame = 0; frame < 120; ++frame) {
                    box.wake();
                    world.step();
                }
                check(box.transform.position.y < 2.0f,
                      "lightweight substeps kept a stale contact after separation");
            }
            // 5. Non-empty constraint array + approaching box (exercises the
            //    [speculative_margin, 2*fat_margin] dead zone when contacts
            //    already exist in the world).
            for (float y0 : {0.55f, 1.5f}) {
                World world(config(hz, track));
                world.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).build();
                auto &resting = world.create_body().at(-5, .5f).box(.5f, .5f)
                                    .friction(.6f).restitution(0).build();
                auto &falling = world.create_body().at(5, y0).box(.5f, .5f)
                                    .friction(.6f).restitution(0).build();
                resting.linear_damping = resting.angular_damping = 0;
                falling.linear_damping = falling.angular_damping = 0;
                for (int frame = 0; frame < 180; ++frame) {
                    resting.wake();
                    falling.wake();
                    world.step();
                    check(falling.transform.position.y > 0.1f,
                          "lightweight substeps tunneled a falling box with an existing contact");
                }
            }
            // 6. Existing contact + slow horizontal box approaching a wall.
            {
                World::Config cfg = config(hz, track);
                cfg.gravity = {};
                World world(cfg);
                world.create_body().static_body().at(-10, -.5f).box(5, .5f).friction(.6f).build();
                auto &resting = world.create_body().at(-10, .5f).box(.5f, .5f).friction(.6f).build();
                world.create_body().static_body().at(5, 0).box(.5f, 5).friction(.6f).build();
                auto &drifter = world.create_body().at(3, 0).box(.5f, .5f)
                                    .velocity(.5f, 0).friction(.6f).restitution(0).build();
                resting.linear_damping = resting.angular_damping = 0;
                drifter.linear_damping = drifter.angular_damping = 0;
                for (int frame = 0; frame < 300; ++frame) {
                    resting.wake();
                    drifter.wake();
                    world.step();
                    check(drifter.transform.position.x < 4.2f,
                          "lightweight substeps let a slow box pass through a wall with an existing contact");
                }
            }
            // 7. Many resting contacts + 1 slow approaching box (below the
            //    majority guard, ensuring a retained frame never freezes detection).
            {
                World::Config cfg = config(hz, track);
                cfg.gravity = {};
                World world(cfg);
                world.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).build();
                std::vector<Body *> dyn;
                for (int i = 0; i < 10; ++i) {
                    auto &r = world.create_body().at(-30.0f + float(i) * 3.0f, .5f)
                                  .box(.5f, .5f).friction(.6f).build();
                    r.linear_damping = r.angular_damping = 0;
                    dyn.push_back(&r);
                }
                auto &approacher = world.create_body().at(30, .65f).box(.5f, .5f)
                                       .velocity(0, -.3f).friction(.6f).restitution(0).build();
                approacher.linear_damping = approacher.angular_damping = 0;
                dyn.push_back(&approacher);
                for (int frame = 0; frame < 300; ++frame) {
                    for (auto *b : dyn) b->wake();
                    world.step();
                    check(approacher.transform.position.y > 0.1f,
                          "lightweight substeps missed a slow approach beside resting contacts");
                }
            }
            // 8. Ten boxes dropped from staggered heights all land cleanly.
            {
                World world(config(hz, track));
                world.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).build();
                std::vector<Body *> dyn;
                for (int i = 0; i < 10; ++i) {
                    auto &b = world.create_body().at(-15.0f + float(i) * 3.0f, 1.0f + float(i) * .8f)
                                  .box(.5f, .5f).friction(.6f).restitution(0).build();
                    b.linear_damping = b.angular_damping = 0;
                    dyn.push_back(&b);
                }
                for (int frame = 0; frame < 240; ++frame) {
                    for (auto *b : dyn) b->wake();
                    world.step();
                }
                for (auto *b : dyn)
                    check(b->transform.position.y > 0.1f && b->transform.position.y < 0.8f,
                          "lightweight substeps tunneled one of the staggered falling boxes");
            }
            // 9. Trigger present in the world (exercises end-of-frame event
            //    broadphase sync not hiding motion from the next frame).
            {
                World world(config(hz, track));
                world.create_body().static_body().at(0, -.5f).box(100, .5f).friction(.6f).build();
                world.create_body().static_body().at(50, 50).box(1, 1).trigger().build();
                auto &box = world.create_body().at(0, 5).box(.5f, .5f)
                                .friction(.6f).restitution(0).build();
                box.linear_damping = box.angular_damping = 0;
                for (int frame = 0; frame < 240; ++frame) {
                    box.wake();
                    world.step();
                    check(box.transform.position.y > 0.1f,
                          "lightweight substeps tunneled when a trigger was present");
                }
                check(box.transform.position.y > 0.3f && box.transform.position.y < 0.8f,
                      "lightweight substeps failed to settle with a trigger present");
            }
        }
    }
}

static void milestone_regressions() {
    // 1. Local-space Box raycast matches polygon oracle (rotated, axis-aligned, inside, miss).
    {
        const Shape box_shape = Box{{0.7f, 0.35f}};
        const Shape poly_shape = Polygon{{{-0.7f, -0.35f}, {0.7f, -0.35f}, {0.7f, 0.35f}, {-0.7f, 0.35f}}};
        for (float angle : {0.0f, 0.43f, -1.17f, 1.5707963f}) {
            const Transform tf{{1.25f, -0.8f}, angle};
            for (int i = 0; i < 36; ++i) {
                const float th = float(i) * 0.1745329f;
                const Vec2 dir{std::cos(th), std::sin(th)};
                const Vec2 origins[3] = {
                    tf.position - dir * 3.0f,
                    tf.position - dir * 3.0f + Vec2{-dir.y, dir.x} * 0.4f,
                    tf.position + Vec2{0.1f, -0.05f} // inside box
                };
                for (Vec2 o : origins) {
                    const auto hb = ray_shape(o, dir, 20.0f, box_shape, tf, 7);
                    const auto hp = ray_shape(o, dir, 20.0f, poly_shape, tf, 7);
                    check(hb.has_value() == hp.has_value(), "Box raycast hit/miss disagreed with polygon oracle");
                    if (hb && hp) {
                        check(std::abs(hb->distance - hp->distance) < 1e-4f,
                              "Box raycast distance disagreed with polygon oracle");
                        check((hb->normal - hp->normal).length() < 1e-4f,
                              "Box raycast normal disagreed with polygon oracle");
                    }
                }
            }
        }
    }
    // 2. Optimized DynamicTree::raycast_clipped matches brute force across a 2D box grid.
    {
        World::Config idx_cfg, brute_cfg;
        idx_cfg.gravity = brute_cfg.gravity = {};
        brute_cfg.enable_broadphase = false;
        World indexed(idx_cfg), brute(brute_cfg);
        for (int r = 0; r < 12; ++r) {
            for (int c = 0; c < 12; ++c) {
                const float ang = ((r + c) & 1) ? 0.35f : 0.0f;
                indexed.create_body().static_body().at(float(c) * 3.0f, float(r) * 3.0f)
                    .angle(ang).box(0.5f, 0.5f).build();
                brute.create_body().static_body().at(float(c) * 3.0f, float(r) * 3.0f)
                    .angle(ang).box(0.5f, 0.5f).build();
            }
        }
        indexed.query_batch([&](const auto &q) {
            for (int i = 0; i < 40; ++i) {
                const float th = float(i) * 0.1570796f + 0.11f;
                const Vec2 dir{std::cos(th), std::sin(th)};
                const Vec2 origin{1.5f + float(i % 8) * 3.0f, 1.5f + float(i / 8) * 6.0f};
                const auto hi = q.raycast(origin, dir, 100.0f);
                const auto hb = brute.raycast(origin, dir, 100.0f);
                check(hi.has_value() == hb.has_value(), "BVH raycast hit/miss disagreed with brute force");
                if (hi && hb)
                    check(std::abs(hi->distance - hb->distance) < 1e-4f,
                          "BVH raycast distance disagreed with brute force");
            }
        });
    }
    // 3. Flattened buffered HingeJoint velocity solve matches unbuffered solve.
    {
        auto run_chain = [](bool buffered) {
            World::Config cfg;
            cfg.buffered_velocities = buffered;
            cfg.ccd.enabled = false;
            World w(cfg);
            auto &anchor = w.create_body().static_body().at(0, 5).box(0.1f, 0.1f).build();
            std::vector<Body *> links{&anchor};
            for (int i = 1; i <= 8; ++i) {
                auto &b = w.create_body().at(float(i) * 0.5f, 5).box(0.25f, 0.05f).build();
                b.linear_damping = b.angular_damping = 0;
                auto &j = w.add_hinge_joint_at(*links.back(), b, {float(i) * 0.5f - 0.25f, 5});
                j.collide_connected = false;
                if (i == 1)
                    j.motor(1.5f, 50.0f).limit(-1.0f, 1.0f);
                links.push_back(&b);
            }
            for (int f = 0; f < 120; ++f)
                w.step();
            std::vector<Transform> out;
            for (auto *b : links)
                out.push_back(b->transform);
            return out;
        };
        const auto a = run_chain(true), b = run_chain(false);
        for (std::size_t i = 0; i < a.size(); ++i) {
            check((a[i].position - b[i].position).length() < 1e-5f &&
                      std::abs(a[i].angle - b[i].angle) < 1e-5f,
                  "buffered flattened HingeJoint diverged from direct solve");
        }
    }
    // 4. All-sleeping fast path wakes cleanly in both default and strict tracking modes.
    for (bool track : {true, false}) {
        World::Config cfg;
        cfg.track_direct_field_writes = track;
        World w(cfg);
        auto &floor = w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        auto &box = w.create_body().at(0, 0.5f).box(0.5f, 0.5f).restitution(0).build();
        for (int f = 0; f < 240; ++f)
            w.step();
        check(box.sleeping, "sleep fast-path test box did not sleep");
        w.step();
        check(w.step_statistics().stationary_steps == 1 &&
                  w.step_statistics().active_constraints == 0,
              "all-sleeping fast path did not report stationary step");
        if (track)
            floor.transform.position.y = -5.0f;
        else
            floor.set_position({0, -5.0f});
        w.step();
        check(!box.sleeping && box.velocity.y < 0.0f,
              "all-sleeping fast path missed floor move wakeup");
    }
    // 5. Configurable TGS relaxation_iterations stays stable on a 20-box stack.
    for (int relax : {1, 2}) {
        World::Config cfg;
        cfg.solver_iterations = 4;
        cfg.substeps = 4;
        cfg.lightweight_substeps = true;
        cfg.contact_hertz = 30.0f;
        cfg.relaxation_iterations = relax;
        World w(cfg);
        w.create_body().static_body().at(0, -0.5f).box(50, 0.5f).friction(0.6f).build();
        std::vector<Body *> boxes;
        for (int i = 0; i < 20; ++i)
            boxes.push_back(&w.create_body().at(0, 0.5f + float(i) * 1.01f)
                                 .box(0.5f, 0.5f).friction(0.6f).restitution(0).build());
        for (int f = 0; f < 240; ++f) {
            for (auto *b : boxes) b->wake();
            w.step();
        }
        check(std::abs(boxes.back()->transform.position.y - 19.5f) < 0.35f,
              "configured TGS relaxation_iterations failed to hold 20-box stack");
    }
}

int main() try {
    queries(); filters(); solver_paths(); swept_envelopes(); soft_contacts(); simd_contacts(); translated_contacts();
    block_packet_complementarity(); packet_and_iteration_options(); mixed_wave_topology(); connected_packet_waves(); parallel_packet_tails();
    strict_controlled_writes(); graph_colored_simd_stacks(); lightweight_substeps_quality();
    lightweight_angular_sweep_gate();
    lightweight_separated_contacts();
    milestone_regressions();
    std::cout << "runtime optimization regressions passed\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << "FAIL " << e.what() << '\n';
    return 1;
}
