#include <butter/physics2d/butter2d.h>

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

using namespace butter::physics2d;

static void test_chain_smooth_sliding_no_snag() {
    World::Config cfg = World::Config::game_default();
    cfg.gravity = {0.0f, -10.0f};
    World world(cfg);

    // 20-segment flat terrain chain from x = -2 to x = +18 at y = 0.
    std::vector<Vec2> pts;
    for (int i = 0; i <= 20; ++i)
        pts.push_back({-2.0f + float(i) * 1.0f, 0.0f});

    world.create_body().static_body().at(0.0f, 0.0f).chain(pts, false, 0.1f)
        .friction(0.0f).restitution(0.0f).build();

    auto &slider = world.create_body().dynamic().at(0.0f, 0.5f).box(0.5f, 0.5f)
                       .mass(1.0f).velocity(6.0f, 0.0f).friction(0.0f).restitution(0.0f).build();
    slider.linear_damping = 0.0f;
    slider.angular_damping = 0.0f;

    for (int f = 0; f < 120; ++f) {
        world.step(1.0f / 60.0f);
        // Box must NOT catch/snag on any of the 19 internal seams!
        assert(std::abs(slider.velocity.x - 6.0f) < 0.15f);
        assert(std::abs(slider.transform.angle) < 0.05f);
    }
    assert(slider.transform.position.x > 11.5f);
    std::cout << "[PASS] chain_smooth_sliding_no_snag (x=" << slider.transform.position.x
              << ", vx=" << slider.velocity.x << ")\n";
}

static void test_chain_and_mesh_continuous_ccd() {
    World::Config cfg = World::Config::game_default();
    cfg.gravity = {0.0f, 0.0f};
    World world(cfg);

    // Vertical chain wall at x = 0 from y = -5 to y = +5 (thin 0.06m ribbon)
    std::vector<Vec2> wall_pts = {{0.0f, 5.0f}, {0.0f, 0.0f}, {0.0f, -5.0f}};
    world.create_body().static_body().at(0.0f, 0.0f).chain(wall_pts, false, 0.06f).build();

    // Fast bullet fired at 150 m/s -> moves 2.5m per step across a 0.06m chain!
    auto &bullet = world.create_body().dynamic().at(-4.0f, 0.5f).circle(0.15f)
                       .mass(1.0f).velocity(150.0f, 0.0f).bullet(true).build();
    bullet.linear_damping = 0.0f;

    for (int f = 0; f < 30; ++f) {
        world.step(1.0f / 60.0f);
        // Must NEVER tunnel past x = 0!
        assert(bullet.transform.position.x < 0.0f);
    }

    // ShapeCast against the same Chain terrain
    auto hit = world.shape_cast(Circle{0.2f}, Transform{{-3.0f, 0.5f}, 0.0f}, {6.0f, 0.0f}, 1.0f, &bullet);
    assert(hit.has_value());
    assert(hit->fraction > 0.35f && hit->fraction < 0.55f);
    std::cout << "[PASS] chain_and_mesh_continuous_ccd (bullet_x=" << bullet.transform.position.x
              << ", cast_f=" << hit->fraction << ")\n";
}

static void test_query_filter_all_queries() {
    World world(World::Config::game_default());

    auto &ghost = world.create_body().static_body().at(2.0f, 0.0f).box(0.5f, 2.0f).build();
    ghost.user_data = 1; // Filtered out by query filter
    auto &solid = world.create_body().static_body().at(5.0f, 0.0f).box(0.5f, 2.0f).build();
    solid.user_data = 2; // Included

    World::QueryFilter only_solid = [](const Body &b, const Fixture *) { return b.user_data == 2; };

    // 1. raycast with filter skips ghost at x=2 and hits solid at x=5 (left face x=4.5)
    auto r = world.raycast({0.0f, 0.0f}, {1.0f, 0.0f}, 10.0f, only_solid);
    assert(r.has_value() && r->body_index == solid.slot && std::abs(r->distance - 4.5f) < 1e-3f);

    // 2. query_aabb with filter returns only solid
    auto aabb_hits = world.query_aabb(AABB{{-1.0f, -1.0f}, {10.0f, 1.0f}}, only_solid);
    assert(aabb_hits.size() == 1 && aabb_hits[0] == &solid);

    // 3. shape_cast with filter skips ghost and hits solid
    auto sc = world.shape_cast(Circle{0.5f}, Transform{{0.0f, 0.0f}, 0.0f}, {10.0f, 0.0f}, 1.0f,
                               nullptr, only_solid);
    assert(sc.has_value() && sc->body_index == solid.slot && std::abs(sc->fraction - 0.4f) < 0.02f);

    // 4. closest_point with filter skips closer ghost and returns solid
    auto cp = world.closest_point({0.0f, 0.0f}, 10.0f, nullptr, only_solid);
    assert(cp.has_value() && cp->body_index == solid.slot && std::abs(cp->distance - 4.5f) < 1e-3f);

    // 5. QueryBatch with filter matches all 4
    world.query_batch([&](const World::QueryBatch &q) {
        auto br = q.raycast({0.0f, 0.0f}, {1.0f, 0.0f}, 10.0f, only_solid);
        assert(br.has_value() && br->body_index == solid.slot);
        auto ba = q.query_aabb(AABB{{-1.0f, -1.0f}, {10.0f, 1.0f}}, only_solid);
        assert(ba.size() == 1 && ba[0] == &solid);
        auto bs = q.shape_cast(Circle{0.5f}, Transform{{0.0f, 0.0f}, 0.0f}, {10.0f, 0.0f}, 1.0f,
                               nullptr, only_solid);
        assert(bs.has_value() && bs->body_index == solid.slot);
        auto bc = q.closest_point({0.0f, 0.0f}, 10.0f, nullptr, only_solid);
        assert(bc.has_value() && bc->body_index == solid.slot);
    });
    std::cout << "[PASS] query_filter_all_queries\n";
}

static void test_config_presets() {
    const std::vector<World::Config> presets = {
        World::Config::game_default(),
        World::Config::high_stability(),
        World::Config::high_throughput(),
    };
    for (const auto &cfg : presets) {
        World world(cfg);
        world.create_body().static_body().at(0.0f, -1.0f).box(20.0f, 1.0f).build();
        Body *top = nullptr;
        for (int i = 0; i < 8; ++i)
            top = &world.create_body().dynamic().at(0.0f, 0.5f + float(i) * 1.0f)
                       .box(0.5f, 0.5f).mass(1.0f).build();
        for (int f = 0; f < 120; ++f)
            world.step(1.0f / 60.0f);
        assert(std::abs(top->transform.position.y - 7.5f) < 0.1f);
        const Transform interp = world.sample_transform(*top, 0.5f);
        assert(std::isfinite(interp.position.y));
    }
    std::cout << "[PASS] config_presets (game_default, high_stability, high_throughput)\n";
}

int main() {
    test_chain_smooth_sliding_no_snag();
    test_chain_and_mesh_continuous_ccd();
    test_query_filter_all_queries();
    test_config_presets();
    std::cout << "All chain, Mesh CCD, QueryFilter, and Config preset tests passed.\n";
    return 0;
}
