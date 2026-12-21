#include <butter/physics2d/butter2d.h>
#include <iostream>
#include <stdexcept>
#include <tuple>
using namespace butter::physics2d;
static void require(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
// The scalar sweep remains an independent reference for single-point
// contacts. Include speculative separation, friction and reversed motion.
static void compare_circle_sweeps() {
    World::Config cfg;
    World buffered(cfg);
    cfg.buffered_velocities = false;
    World scalar(cfg);
    auto populate = [](World &w) {
        w.create_body().static_body().at(0, -.5f).box(12, .5f).build();
        std::vector<Body *> bodies;
        for (int i = 0; i < 30; ++i) {
            const int row = i / 6;
            auto &body = w.create_body().at((i % 6 - 2.5f) * .84f + (row % 2) * .14f, .42f + .83f * row)
                             .circle(.4f).mass(1.f + i % 3).friction(.6f).restitution(.1f).build();
            body.fixed_rotation = i % 7 == 0;
            bodies.push_back(&body);
        }
        return bodies;
    };
    const auto a = populate(buffered), b = populate(scalar);
    std::size_t warm = 0;
    for (int f = 0; f < 150; ++f) {
        if (f == 35 || f == 60) {
            const Vec2 kick{f == 35 ? 3.f : -3.f, 1.f};
            a[14]->velocity = b[14]->velocity = kick;
            a[14]->wake();
            b[14]->wake();
        }
        buffered.step();
        scalar.step();
        warm += buffered.step_statistics().warm_started_points;
        require(buffered.step_statistics().warm_started_points == scalar.step_statistics().warm_started_points,
                "contact warm start changed");
        for (std::size_t i = 0; i < a.size(); ++i) {
            const auto &x = *a[i], &y = *b[i];
            require((x.transform.position - y.transform.position).length() < 1e-5f &&
                    std::abs(x.transform.angle - y.transform.angle) < 1e-5f &&
                    (x.velocity - y.velocity).length() < 1e-5f &&
                    std::abs(x.angular_velocity - y.angular_velocity) < 1e-5f &&
                    x.sleeping == y.sleeping, "dynamic point sweep diverged from scalar solver");
        }
    }
    require(warm > 0, "circle scene did not exercise warm starting");
}

static void test_isolated_kinematics() {
    for (bool direct : {false, true}) {
        World::Config cfg;
        cfg.gravity = {};
        cfg.track_direct_field_writes = direct;
        World w(cfg);
        auto &ball = w.create_body().at(0, 0).circle(.5f).build();
        auto &platform = w.create_body().kinematic().at(-12, 0).box(.5f, .5f).velocity(3, 0).build();
        auto &other = w.create_body().kinematic().at(2, 10).circle(.25f).velocity(0, 3).build();
        for (int i = 0; i < 80; ++i) w.step();
        require(ball.sleeping && w.step_statistics().isolated_kinematics == 2,
                "isolated platforms did not reuse a sleeping world");
        require(w.step_statistics().stationary_steps == 0 && w.step_statistics().detection_passes == 0,
                "isolated movement performed a full detection pass");
        require(std::abs(platform.transform.position.x + 8) < .001f &&
                std::abs(other.transform.position.y - 14) < .001f, "isolated motion drifted");
        require(w.query_aabb({{-8.1f, -.1f}, {-7.9f, .1f}}).size() == 1 &&
                w.query_aabb({{-12.1f, -.1f}, {-11.9f, .1f}}).empty(), "isolated proxy was stale");
        for (int i = 0; i < 4; ++i) w.step();
        // The end pose is clear, but the swept path crosses the sleeper.
        platform.velocity = {960, 0};
        w.step();
        require(w.step_statistics().isolated_kinematics == 0 &&
                !ball.sleeping && ball.velocity.x > 0, "kinematic swept through a sleeping body");
    }
    World w;
    auto &a = w.create_body().kinematic().at(-3, 0).circle(.25f).build();
    auto &b = w.create_body().kinematic().at(0, -3).circle(.25f).build();
    w.step();
    a.velocity = {360, 0};
    b.velocity = {0, 360};
    w.step();
    require(w.step_statistics().isolated_kinematics == 0 &&
            w.step_statistics().detection_passes > 0, "crossing paths were treated as isolated");
}

static void test_sleeping_trigger_edit() {
    World::Config cfg;
    cfg.gravity = {};
    World w(cfg);
    // 2D candidate pairs require at least one dynamic body.
    auto &sensor = w.create_body().dynamic().at(20, 0).box(.25f, .25f).trigger().build();
    auto &mover = w.create_body().kinematic().velocity(3, 0).circle(.25f).build();
    int enters = 0, exits = 0;
    w.on_trigger = [&](Body &, Body &, bool entered) { ++(entered ? enters : exits); };
    for (int i = 0; i < 60; ++i) w.step();
    require(sensor.sleeping && w.step_statistics().isolated_kinematics == 1, "isolated trigger scene did not settle");
    sensor.transform.position = mover.transform.position;
    w.step();
    require(enters == 1 && exits == 0, "direct trigger edit did not invalidate idle motion");
    for (int i = 0; i < 30; ++i) w.step();
    require(enters == 1 && exits == 1, "idle motion lost or repeated a trigger transition");
}

static void test_circle_candidate_margin() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.ccd.enabled = false;
    World w(cfg);
    w.create_body().circle(.5f).build();
    auto &b = w.create_body().at(.9f, .9f).circle(.5f).build();
    w.step();
    require(w.step_statistics().candidate_pairs > 0 && w.step_statistics().fixture_pairs == 0,
            "a separated circle pair reached contact assembly");
    b.set_position({1.05f, 0});
    w.step();
    require(w.step_statistics().constraints == 1, "lost speculative circle contact");
    b.set_position({.9f, .9f});
    w.step();
    require(w.step_statistics().constraints == 0, "separated circle pair retained a constraint");
}

int main() try {
    compare_circle_sweeps();
    test_isolated_kinematics();
    test_sleeping_trigger_edit();
    test_circle_candidate_margin();
    // Stack storage and the unbounded fallback must preserve the public vertex
    // conversion, including empty/degenerate polygons and capsule fallback.
    {
        std::vector<Shape> shapes{Box{{.7f, .3f}}, Capsule{.2f, .6f}, Circle{.3f}};
        for (int n : {0, 1, 3, 16, 17, 64}) {
            Polygon p;
            for (int i = 0; i < n; ++i) {
                float angle = 6.2831853f * i / n;
                p.vertices.push_back({std::cos(angle), std::sin(angle)});
            }
            shapes.push_back(p);
        }
        for (const auto &shape : shapes) {
            Transform transform{{2.3f, -4.1f}, .731f};
            const auto expected = world_vertices(shape, transform);
            const shape_detail::WorldVertices storage(shape, transform);
            const auto actual = storage.view();
            require(actual.size() == expected.size() &&
                        std::equal(actual.begin(), actual.end(), expected.begin()),
                    "temporary vertex storage changed geometry");
        }
    }
    {
        World::Config cfg;
        cfg.gravity = {};
        cfg.ccd.enabled = false;
        World w(cfg);
        auto &a = w.create_empty_body();
        auto &b = w.create_empty_body();
        b.transform.position = {2.001f, 0};
        Fixture f;
        f.shape = Circle{1};
        w.add_fixture(a, f);
        w.add_fixture(b, f);
        int enters = 0;
        w.on_contact = [&](Fixture &, Fixture &, bool enter) { enters += enter; };
        w.step();
        w.step();
        require(enters == 0, "proximity constraint became a discrete contact event");
    }
    // Reused broadphase buffers must match brute force after public edits,
    // changes to proxy size/type, body insertion and body removal.
    World::Config config;
    config.gravity = {};
    World indexed(config);
    config.enable_broadphase = false;
    World oracle(config);
    std::vector<Body *> a, b;
    for (int i = 0; i < 100; ++i) {
        for (auto pair : {std::make_pair(&indexed, &a), std::make_pair(&oracle, &b)}) {
            auto &body = pair.first->create_body()
                             .at(float(i % 10), float(i / 10))
                             .box(.6f, .6f)
                             .trigger()
                             .build();
            body.user_data = i;
            pair.second->push_back(&body);
        }
    }
    using Event = std::tuple<std::uint64_t, std::uint64_t, bool>;
    std::vector<Event> x, y;
    indexed.on_trigger = [&](Body &p, Body &q, bool enter) {
        x.emplace_back(p.user_data, q.user_data, enter);
    };
    oracle.on_trigger = [&](Body &p, Body &q, bool enter) {
        y.emplace_back(p.user_data, q.user_data, enter);
    };
    for (int frame = 0; frame < 12; ++frame) {
        if (frame == 2 || frame == 6)
            for (int i = 0; i < 100; ++i) {
                a[i]->transform.position.x += float(i % 3) * .2f;
                b[i]->transform = a[i]->transform;
                a[i]->transform.angle = b[i]->transform.angle = float(i % 4) * .2f;
            }
        if (frame == 4) {
            a[0]->shape = b[0]->shape = Box{{100, .1f}};
        }
        if (frame == 5) {
            a[1]->type = b[1]->type = BodyType::Static;
        }
        if (frame == 7) {
            a[2]->collision_mask = b[2]->collision_mask = 0;
        }
        x.clear();
        y.clear();
        indexed.step();
        oracle.step();
        require(indexed.broadphase_candidate_count() == oracle.broadphase_candidate_count(),
                "broadphase missed a pair after mutation");
        std::sort(x.begin(), x.end());
        std::sort(y.begin(), y.end());
        require(x == y, "cached event transitions differ from brute force");
    }
    indexed.destroy_body(*a.back());
    oracle.destroy_body(*b.back());
    indexed.create_body().at(4, 4).circle(.4f).trigger().build();
    oracle.create_body().at(4, 4).circle(.4f).trigger().build();
    indexed.step();
    oracle.step();
    require(indexed.broadphase_candidate_count() == oracle.broadphase_candidate_count(),
            "replaced body reused stale broadphase indices");

    // Resting groups retain contact state, but do no iterative solver work.
    // Force, teleport, geometry, local offset and filtering changes must wake
    // supported bodies and invalidate geometry/contact reuse.
    for (int mutation = 0; mutation < 8; ++mutation) {
        World w;
        auto &floor = w.create_empty_body();
        floor.type = BodyType::Static;
        floor.inverse_mass = floor.inverse_inertia = 0;
        Fixture f;
        f.shape = Box{{10, .5f}};
        floor.transform.position = {0, -.5f};
        auto &fixture = w.add_fixture(floor, f);
        auto &box = w.create_body().at(0, .5f).box(.5f, .5f).restitution(0).build();
        std::size_t reused = 0;
        for (int i = 0; i < 180; ++i) {
            w.step();
            reused += w.step_statistics().cached_manifolds + w.step_statistics().unchanged_contact_steps;
        }
        require(box.sleeping && reused > 0, "resting geometry did not reuse its manifold");
        w.step();
        require(w.step_statistics().active_constraints == 0 &&
                    w.step_statistics().position_corrections == 0 &&
                    w.step_statistics().stationary_steps == 1,
                "sleeping group still solved constraints");
        switch (mutation) {
        case 0:
            box.force = {20, 0};
            break;
        case 1:
            floor.transform.position.y = -10;
            break;
        case 2:
            fixture.shape = Circle{.01f};
            break;
        case 3:
            fixture.local.position.y = -10;
            break;
        case 4:
            fixture.collision_mask = 0;
            break;
        case 5:
            w.contact_filter = [](const Fixture &, const Fixture &) { return false; };
            break;
        case 6:
            w.destroy_fixture(fixture);
            break;
        case 7:
            w.destroy_body(floor);
            break;
        }
        w.step();
        require(!box.sleeping, "public edit or force failed to wake supported body");
        require(w.step_statistics().stationary_steps == 0,
                "woken body incorrectly used stationary world path");
        if (mutation == 0)
            require(box.velocity.x > 0, "force applied to sleeping body was lost");
        else
            require(box.velocity.y < 0, "invalidated support prevented gravity");
    }

    {
        World w;
        auto &body = w.create_empty_body();
        body.type = BodyType::Kinematic;
        w.step();
        require(w.step_statistics().stationary_steps == 1,
                "stationary kinematic prevented resting path");
        body.velocity = {60, 0};
        w.step();
        require(std::abs(body.transform.position.x - 1) < 1e-5f &&
                    w.step_statistics().stationary_steps == 0,
                "moving kinematic skipped integration");
        body.velocity = {};
        body.angular_velocity = 60;
        w.step();
        require(std::abs(body.transform.angle - 1) < 1e-5f,
                "rotating kinematic skipped integration");
        require(std::abs(w.simulation_time() - 3.0 / 60) < 1e-7,
                "resting path discarded simulation time");
    }

    // A tall sparse bullet layout exercises the coupled CCD path. Its sweep
    // index should query Y intervals rather than all overlapping X intervals.
    Shape shape = Circle{.1f};
    std::vector<Transform> transforms(200);
    std::vector<Vec2> velocities(200, {1, 0});
    std::vector<float> angular(200);
    std::vector<CcdMotion> motions(200);
    for (int i = 0; i < 200; ++i) {
        transforms[i].position = {0, float(i) * 3};
        auto &m = motions[i];
        m.transform = &transforms[i];
        m.velocity = &velocities[i];
        m.angular_velocity = &angular[i];
        m.dynamic = m.bullet = true;
        m.inverse_mass = 1;
        m.colliders.push_back({&shape});
    }
    CcdWorkspace workspace;
    for (int step = 0; step < 3; ++step) {
        auto stats = advance_continuous(motions, 1.f / 60, {}, {}, {}, &workspace);
        require(stats.bounds_tests < 200 && stats.sweeps == 0,
                "CCD index enumerated unrelated vertical pairs");
        require(!stats.limited, "reused CCD workspace retained a limit");
    }
    // Solver islands. Two disjoint piles must never influence each other: the
    // second pile's trajectory has to be identical whether or not the first
    // exists, which is the whole point of solving islands separately.
    {
        // Piles are laid out with a hair of overlap so every box in a pile is
        // already touching its neighbours and the pile is one island from the
        // very first step.
        auto pile = [](World &w, float x) {
            std::vector<Body *> bodies;
            for (int i = 0; i < 4; ++i) {
                auto &body = w.create_body()
                                 .at(x, .5f + float(i) * 0.99f)
                                 .box(.5f, .5f)
                                 .restitution(.2f)
                                 .build();
                bodies.push_back(&body);
            }
            return bodies;
        };
        auto make_floor = [](World &w) {
            auto &floor = w.create_empty_body();
            floor.type = BodyType::Static;
            floor.inverse_mass = floor.inverse_inertia = 0;
            Fixture f;
            f.shape = Box{{40, .5f}};
            floor.transform.position = {0, -.5f};
            w.add_fixture(floor, f);
        };
        World solo, duo;
        make_floor(solo);
        make_floor(duo);
        auto a = pile(solo, 0);
        auto b = pile(duo, 0);
        pile(duo, 25);
        solo.step();
        duo.step();
        require(duo.step_statistics().solver_islands == 2,
                "two disjoint piles must be two islands");
        require(solo.step_statistics().solver_islands == 1,
                "a single pile must be one island");
        for (int step = 0; step < 90; ++step) {
            solo.step();
            duo.step();
            for (std::size_t i = 0; i < a.size(); ++i) {
                const Vec2 delta = a[i]->transform.position - b[i]->transform.position;
                require(delta.length() < 1.0e-6f &&
                            std::abs(a[i]->transform.angle - b[i]->transform.angle) < 1.0e-6f,
                        "an unrelated island changed this pile's trajectory");
            }
        }
    }

    // A pile that is asleep must cost nothing, and disturbing one island must
    // leave the others alone.
    {
        World w;
        auto &floor = w.create_empty_body();
        floor.type = BodyType::Static;
        floor.inverse_mass = floor.inverse_inertia = 0;
        Fixture f;
        f.shape = Box{{40, .5f}};
        floor.transform.position = {0, -.5f};
        w.add_fixture(floor, f);
        std::vector<Body *> piles[3];
        for (int p = 0; p < 3; ++p)
            for (int i = 0; i < 3; ++i)
                piles[p].push_back(&w.create_body()
                                        .at(float(p) * 12.0f - 12.0f, .5f + float(i) * 0.99f)
                                        .box(.5f, .5f)
                                        .restitution(0)
                                        .build());
        w.step();
        require(w.step_statistics().solver_islands == 3, "three piles must be three islands");
        for (int step = 0; step < 240; ++step)
            w.step();
        for (auto &stack : piles)
            for (auto *body : stack)
                require(body->sleeping, "an isolated pile failed to sleep");
        w.step();
        require(w.step_statistics().solver_islands == 0 &&
                    w.step_statistics().active_constraints == 0,
                "a sleeping world still ran the solver");

        // Removing the middle pile compacts the body slots every island is
        // keyed on; the remaining piles must survive that and settle again.
        for (auto *body : piles[1])
            w.destroy_body(*body);
        piles[1] = piles[2];
        require(w.body_count() == 7, "destroy_body left the slot table stale");
        // Slide the whole pile so it stays one island while the other one sleeps.
        for (auto *body : piles[0]) {
            body->wake();
            body->velocity = {1, 0};
        }
        w.step();
        require(w.step_statistics().solver_islands == 1,
                "only the disturbed island should have been solved");
        for (int step = 0; step < 240; ++step)
            w.step();
        for (auto &stack : piles)
            for (auto *body : stack)
                require(body->sleeping, "the world stopped settling after a body removal");
        w.step();
        require(w.step_statistics().solver_islands == 0, "stale island survived a body removal");
    }

    std::cout << "2D optimization regressions passed\n";
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
