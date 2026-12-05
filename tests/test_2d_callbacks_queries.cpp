#include <butter/physics2d/butter2d.h>

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

using namespace butter::physics2d;

static void test_pre_solve_one_way_platform() {
    World::Config cfg;
    cfg.gravity = {0.0f, -10.0f};
    World world(cfg);

    auto &platform = world.create_body().static_body().at(0.0f, 2.0f).box(5.0f, 0.2f).build();
    // Ball starts below platform at y = 0.5 with upward velocity vy = 10 -> passes UP through platform
    auto &ball = world.create_body().dynamic().at(0.0f, 0.5f).circle(0.3f)
                     .mass(1.0f).velocity(0.0f, 10.0f).restitution(0.0f).build();
    ball.linear_damping = 0.0f;

    const float platform_top = 2.2f;
    world.on_pre_solve = [&](World::PreSolveContact &c) {
        const Body *other = (c.body_a == &platform) ? c.body_b : (c.body_b == &platform ? c.body_a : nullptr);
        if (!other) return;
        // Disable contact if ball is moving upward or its bottom is below the platform surface
        if (other->velocity.y > 0.0f || (other->transform.position.y - 0.3f) < platform_top - 0.15f)
            c.enabled = false;
    };

    bool went_above = false;
    for (int f = 0; f < 180; ++f) {
        world.step(1.0f / 60.0f);
        if (ball.transform.position.y > 3.5f)
            went_above = true;
    }
    assert(went_above);
    // Should have landed and rested on top of the platform at y ~ 2.2 + 0.3 = 2.5
    assert(std::abs(ball.transform.position.y - 2.5f) < 0.05f);
    std::cout << "[PASS] pre_solve_one_way_platform (final_y=" << ball.transform.position.y << ")\n";
}

static void test_pre_solve_dynamic_material() {
    World::Config cfg;
    cfg.gravity = {0.0f, -10.0f};
    World world(cfg);

    world.create_body().static_body().at(0.0f, -1.0f).box(20.0f, 1.0f).friction(0.9f).restitution(0.0f).build();
    auto &box = world.create_body().dynamic().at(0.0f, 2.0f).box(0.5f, 0.5f)
                    .mass(1.0f).velocity(5.0f, 0.0f).friction(0.9f).restitution(0.0f).build();
    box.linear_damping = 0.0f;

    // Override friction -> 0 and restitution -> 0.85 dynamically in PreSolve
    world.on_pre_solve = [](World::PreSolveContact &c) {
        c.friction = 0.0f;
        c.restitution = 0.85f;
    };

    bool bounced = false;
    for (int f = 0; f < 90; ++f) {
        world.step(1.0f / 60.0f);
        if (box.velocity.y > 2.5f)
            bounced = true;
    }
    assert(bounced);
    // Frictionless slide: horizontal velocity should stay near 5.0 m/s
    assert(std::abs(box.velocity.x - 5.0f) < 0.1f);
    std::cout << "[PASS] pre_solve_dynamic_material (vx=" << box.velocity.x << ")\n";
}

static void test_post_solve_impulse_feedback() {
    World::Config cfg;
    cfg.gravity = {0.0f, -10.0f};
    cfg.ccd.bullets_only = true; // Solver absorbs the full impact impulse
    World world(cfg);

    world.create_body().static_body().at(0.0f, -1.0f).box(20.0f, 1.0f).build();
    world.create_body().dynamic().at(0.0f, 5.0f).box(0.5f, 0.5f).mass(2.0f).build();

    float max_normal_impulse = 0.0f;
    float last_normal_impulse = 0.0f;
    int callback_count = 0;
    world.on_post_solve = [&](const World::PostSolveContact &c) {
        ++callback_count;
        last_normal_impulse = c.normal_impulse;
        if (c.normal_impulse > max_normal_impulse)
            max_normal_impulse = c.normal_impulse;
    };

    for (int f = 0; f < 120; ++f)
        world.step(1.0f / 60.0f);

    assert(callback_count > 10);
    // Impact velocity ~ sqrt(2*10*4.5) ~ 9.5 m/s, mass=2 -> impulse ~ 19 N*s
    assert(max_normal_impulse > 10.0f);
    // Settled impulse ~ m * g * dt = 2 * 10 / 60 = 0.333 N*s
    assert(last_normal_impulse > 0.25f && last_normal_impulse < 0.45f);
    std::cout << "[PASS] post_solve_impulse_feedback (max_imp=" << max_normal_impulse
              << ", rest_imp=" << last_normal_impulse << ")\n";
}

static void test_shape_cast_queries() {
    World world;
    auto &wall = world.create_body().static_body().at(5.0f, 0.0f).box(0.5f, 4.0f).build();
    auto &self = world.create_body().dynamic().at(0.0f, 0.0f).circle(0.5f).build();

    // Sweep a circle of radius 0.5 from x=0 to x=10 -> hits wall left face (x=4.5) when center at x=4.0 -> fraction=0.4
    auto hit = world.shape_cast(Circle{0.5f}, Transform{{0.0f, 0.0f}, 0.0f}, {10.0f, 0.0f}, 1.0f, &self);
    assert(hit.has_value());
    assert(hit->body_index == wall.slot);
    assert(std::abs(hit->fraction - 0.4f) < 0.01f);
    assert(hit->normal.x < -0.9f);

    // Without ignore, hits `self` immediately at fraction == 0
    auto self_hit = world.shape_cast(Circle{0.5f}, Transform{{0.0f, 0.0f}, 0.0f}, {10.0f, 0.0f});
    assert(self_hit.has_value());
    assert(self_hit->body_index == self.slot);
    assert(self_hit->fraction == 0.0f);

    // QueryBatch::shape_cast matches
    world.query_batch([&](const World::QueryBatch &q) {
        auto bhit = q.shape_cast(Box{{0.5f, 0.5f}}, Transform{{0.0f, 0.0f}, 0.0f}, {10.0f, 0.0f}, 1.0f, &self);
        assert(bhit.has_value());
        assert(bhit->body_index == wall.slot);
        assert(std::abs(bhit->fraction - 0.4f) < 0.01f);
    });
    std::cout << "[PASS] shape_cast_queries (fraction=" << hit->fraction << ")\n";
}

static void test_closest_point_queries() {
    World world;
    auto &box = world.create_body().static_body().at(0.0f, 0.0f).box(1.0f, 1.0f).build();
    auto &cir = world.create_body().static_body().at(5.0f, 0.0f).circle(0.5f).build();
    auto &cap = world.create_body().static_body().at(-5.0f, 0.0f).capsule(0.5f, 1.0f).build();

    // Outside box at (2.0, 0.0): closest point is (1.0, 0.0), dist = 1.0
    auto h1 = world.closest_point({2.0f, 0.0f}, 5.0f);
    assert(h1.has_value() && h1->body_index == box.slot && !h1->inside);
    assert(std::abs(h1->distance - 1.0f) < 1e-4f);
    assert(std::abs(h1->point.x - 1.0f) < 1e-4f && std::abs(h1->point.y) < 1e-4f);

    // Inside box at (0.2, 0.3)
    auto h2 = world.closest_point({0.2f, 0.3f}, 5.0f);
    assert(h2.has_value() && h2->body_index == box.slot && h2->inside && h2->distance == 0.0f);

    // Near circle at (6.5, 0.0): dist = 1.0, point = (5.5, 0.0)
    auto h3 = world.closest_point({6.5f, 0.0f}, 5.0f);
    assert(h3.has_value() && h3->body_index == cir.slot && !h3->inside);
    assert(std::abs(h3->distance - 1.0f) < 1e-4f);

    // Near capsule top cap at (-5.0, 2.5): cap top is at y=1.5 -> dist = 1.0
    world.query_batch([&](const World::QueryBatch &q) {
        auto h4 = q.closest_point({-5.0f, 2.5f}, 5.0f);
        assert(h4.has_value() && h4->body_index == cap.slot && !h4->inside);
        assert(std::abs(h4->distance - 1.0f) < 1e-4f);
    });
    std::cout << "[PASS] closest_point_queries\n";
}

static void test_ccd_bullets_only() {
    World::Config cfg;
    cfg.gravity = {0.0f, 0.0f};
    cfg.ccd.enabled = true;
    cfg.ccd.bullets_only = true;
    World world(cfg);

    // Thin static wall at x = 0 (thickness 0.1)
    world.create_body().static_body().at(0.0f, 0.0f).box(0.05f, 5.0f).build();
    // Fast bullet fired at 120 m/s -> must NOT tunnel through thin wall!
    auto &bullet = world.create_body().dynamic().at(-5.0f, 0.0f).box(0.1f, 0.1f)
                       .mass(1.0f).velocity(120.0f, 0.0f).bullet(true).build();
    bullet.linear_damping = 0.0f;

    for (int f = 0; f < 30; ++f) {
        world.step(1.0f / 60.0f);
        assert(bullet.transform.position.x < 0.0f);
    }
    std::cout << "[PASS] ccd_bullets_only (bullet_x=" << bullet.transform.position.x << ")\n";
}

static void test_review_regressions_2d() {
    // 1. Post-solve passes real Fixture* pointers (not Body*).
    {
        World w;
        Body &floor = w.create_empty_body();
        floor.type = BodyType::Static;
        floor.transform.position = {0.0f, -0.5f};
        Fixture f_floor_def{};
        f_floor_def.shape = Box{{10.0f, 0.5f}};
        Fixture &f_floor = w.add_fixture(floor, f_floor_def);

        Body &ball = w.create_empty_body();
        ball.type = BodyType::Dynamic;
        ball.transform.position = {0.0f, 0.45f};
        Fixture f_ball_def{};
        f_ball_def.shape = Circle{0.5f};
        f_ball_def.material.density = 1.0f;
        Fixture &f_ball = w.add_fixture(ball, f_ball_def);

        bool matched = false;
        w.on_post_solve = [&](const World::PostSolveContact &ps) {
            if ((ps.fixture_a == &f_floor && ps.fixture_b == &f_ball) ||
                (ps.fixture_a == &f_ball && ps.fixture_b == &f_floor)) {
                matched = true;
            }
        };
        w.step(1.0f / 60.0f);
        assert(matched);
    }

    // 2. CCD invokes on_pre_solve with the real hit normal (not zero vector).
    {
        World::Config cfg;
        cfg.gravity = {0.0f, 0.0f};
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0.0f).box(0.05f, 5.0f).build();
        Body &bullet = w.create_body().dynamic().bullet(true).at(0.0f, 0.0f).circle(0.2f).velocity(240.0f, 0.0f).build();
        bullet.linear_damping = 0.0f;
        w.on_pre_solve = [](World::PreSolveContact &c) {
            // Only allow contacts with horizontal normal (|nx| > 0.5).
            c.enabled = std::abs(c.normal.x) > 0.5f;
        };
        w.step(1.0f / 60.0f);
        assert(bullet.transform.position.x < 2.0f);
    }

    // 3. Zero-inverse-mass empty body stays stationary under game_default().
    {
        World w(World::Config::game_default());
        Body &empty = w.create_empty_body();
        empty.reset_mass_data();
        assert(empty.inverse_mass == 0.0f);
        w.step(0.1f);
        assert(std::abs(empty.transform.position.y) < 1e-6f);
    }

    // 4. query_aabb requires filter AND overlap on the SAME fixture.
    {
        World w;
        Body &b = w.create_empty_body();
        b.type = BodyType::Static;
        Fixture f0_def{};
        f0_def.shape = Circle{0.5f};
        f0_def.local.position = {0.0f, 0.0f};
        f0_def.user_data = 1;
        Fixture f1_def{};
        f1_def.shape = Circle{0.5f};
        f1_def.local.position = {10.0f, 0.0f};
        f1_def.user_data = 2;
        w.add_fixture(b, f0_def);
        w.add_fixture(b, f1_def);

        const auto hits = w.query_aabb({{-1.0f, -1.0f}, {1.0f, 1.0f}},
                                       [](const Body &, const Fixture *f) {
                                           return f && f->user_data == 2;
                                       });
        assert(hits.empty());
    }

    // 5. CCD applies restitution/friction overrides made by on_pre_solve.
    {
        World::Config cfg;
        cfg.gravity = {0.0f, 0.0f};
        World w(cfg);
        w.create_body().static_body().at(2.0f, 0.0f).box(0.05f, 5.0f).restitution(1.0f).build();
        Body &bullet = w.create_body().dynamic().bullet(true).at(0.0f, 0.0f).circle(0.2f)
                           .velocity(240.0f, 0.0f).restitution(1.0f).build();
        bullet.linear_damping = 0.0f;
        w.on_pre_solve = [](World::PreSolveContact &c) {
            c.restitution = 0.0f;
        };
        w.step(1.0f / 60.0f);
        assert(bullet.transform.position.x < 2.0f);
        assert(std::abs(bullet.velocity.x) < 1.0f);
    }
    std::cout << "[PASS] review_regressions_2d\n";
}

int main() {
    test_pre_solve_one_way_platform();
    test_pre_solve_dynamic_material();
    test_post_solve_impulse_feedback();
    test_shape_cast_queries();
    test_closest_point_queries();
    test_ccd_bullets_only();
    test_review_regressions_2d();
    std::cout << "All callbacks, queries, and bullets_only tests passed.\n";
    return 0;
}
