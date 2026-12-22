#include "butter/butter.h"
#include <array>
#include <cassert>
#include <cmath>
#include <string>
#include <vector>

using namespace butter;
using namespace butter::physics2d;

namespace {

bool approx(float a, float b, float eps = 1e-4f) { return std::abs(a - b) <= eps; }

void case_material_combine_all_modes() {
    auto a = Material{}.set_friction(0.2f).set_restitution(0.4f);
    auto b = Material{}.set_friction(0.8f).set_restitution(0.9f);
    a.friction_combine = CombineMode::Average;
    b.friction_combine = CombineMode::Average;
    assert(approx(Material::combine_friction(a, b), 0.5f));
    a.friction_combine = CombineMode::Minimum;
    assert(approx(Material::combine_friction(a, b), 0.2f));
    a.friction_combine = CombineMode::Maximum;
    b.friction_combine = CombineMode::Maximum;
    assert(approx(Material::combine_friction(a, b), 0.8f));
    a.friction_combine = CombineMode::Multiply;
    b.friction_combine = CombineMode::Multiply;
    assert(approx(Material::combine_friction(a, b), 0.16f));
    a.friction_combine = CombineMode::GeometricMean;
    b.friction_combine = CombineMode::GeometricMean;
    assert(approx(Material::combine_friction(a, b), 0.4f));
}

void case_material_ice_low_friction() {
    World world;
    auto ice = Material{}.set_friction(0.01f).set_friction_combine(CombineMode::Minimum);
    auto rough = Material{}.set_friction(0.9f).set_friction_combine(CombineMode::GeometricMean);
    auto &floor = world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    floor.material = ice;
    auto &box = world.create_body().dynamic().at(0, 0.5f).box(0.5f, 0.5f).velocity(5.0f, 0.0f).build();
    box.material = rough;
    for (int i = 0; i < 60; ++i)
        world.step(1.0f / 60.0f);
    assert(box.velocity.x > 4.2f);
}

void case_collision_matrix_layers() {
    World world;
    world.mutable_config().gravity = {0, 0};
    world.collision_matrix().disable(1, 1);
    world.enable_collision_matrix_filter();
    auto &a = world.create_body().dynamic().at(0, 0).circle(0.6f).collision_filter(1u << 1, 0xFFFFFFFFu).build();
    auto &b = world.create_body().dynamic().at(0.5f, 0).circle(0.6f).collision_filter(1u << 1, 0xFFFFFFFFu).build();
    for (int i = 0; i < 10; ++i)
        world.step(1.0f / 60.0f);
    assert(approx(a.transform.position.x, 0.0f) && approx(b.transform.position.x, 0.5f));
}

void case_collision_matrix_pair_ignore() {
    World world;
    world.mutable_config().gravity = {0, 0};
    auto &a = world.create_body().dynamic().at(0, 0).circle(0.6f).build();
    auto &b = world.create_body().dynamic().at(0.5f, 0).circle(0.6f).build();
    world.collision_matrix().ignore_pair(&a, &b);
    world.enable_collision_matrix_filter();
    for (int i = 0; i < 10; ++i)
        world.step(1.0f / 60.0f);
    assert(approx(a.transform.position.x, 0.0f));
}

void case_query_filter_builder() {
    World world;
    auto &a = world.create_body().dynamic().at(0, 0).circle(0.5f).collision_filter(0b10u, 0xFFFFFFFFu).build();
    auto &b = world.create_body().dynamic().at(2, 0).circle(0.5f).collision_filter(0b10u, 0xFFFFFFFFu).build();
    auto &s = world.create_body().static_body().at(4, 0).circle(0.5f).collision_filter(0b10u, 0xFFFFFFFFu).build();
    auto pred = core::QueryFilterBuilder{}
                    .layer_mask(0b10u)
                    .ignore(&a)
                    .include_triggers(false)
                    .only_dynamic()
                    .build<Body, Fixture>();
    assert(!pred(a, nullptr));
    assert(pred(b, nullptr));
    assert(!pred(s, nullptr));
}

void case_char2d_ground_and_walk() {
    World world;
    world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    auto cc = CharacterController2D::create().at(0, 1.2f).capsule(0.3f, 1.4f).build();
    CharacterController2D::Result r{};
    for (int i = 0; i < 20; ++i)
        r = cc.move(world, {0.1f, -0.2f});
    assert(r.grounded);
    assert(cc.position.x > 1.5f);
    assert(cc.position.y > 0.65f && cc.position.y < 0.85f);
}

void case_char2d_slope_limit() {
    World world;
    world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    world.create_body().static_body().at(2.0f, 1.0f).angle(1.134f).box(2.0f, 0.2f).build();
    auto cc = CharacterController2D::create().at(0.0f, 0.8f).capsule(0.3f, 1.4f).max_slope_degrees(45.0f).build();
    auto r = cc.move(world, {3.0f, -0.1f});
    assert(r.sides || cc.position.x < 2.2f);
}

void case_char2d_step_climb() {
    World world;
    world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    world.create_body().static_body().at(3.0f, 0.1f).box(2.0f, 0.1f).build();
    auto cc = CharacterController2D::create().at(0.5f, 0.72f).capsule(0.3f, 1.4f).step_height(0.35f).build();
    bool stepped = false;
    for (int i = 0; i < 15; ++i) {
        auto r = cc.move(world, {0.15f, -0.05f});
        stepped = stepped || r.stepped;
    }
    assert(stepped || cc.position.y > 0.85f);
}

void case_char2d_moving_platform() {
    World world;
    auto &plat = world.create_body().kinematic().at(0, 0).box(3.0f, 0.25f).build();
    auto cc = CharacterController2D::create().at(0, 1.05f).capsule(0.3f, 1.4f).build();
    auto r1 = cc.move(world, {0, -0.3f});
    assert(r1.grounded && r1.ground_body == &plat);
    plat.transform.position.x += 1.5f;
    world.step(1.0f / 60.0f);
    cc.move(world, {0, -0.05f});
    assert(cc.position.x > 1.2f);
}

void case_char2d_destroyed_moving_platform() {
    World world;
    auto &plat = world.create_body().kinematic().at(0, 0).box(3.0f, 0.25f).build();
    auto cc = CharacterController2D::create().at(0, 1.05f).capsule(0.3f, 1.4f).build();
    auto r1 = cc.move(world, {0, -0.3f});
    assert(r1.grounded && r1.ground_body == &plat && cc.ground_body_id == world.id(plat));

    plat.transform.position.x += 1.5f;
    world.step(1.0f / 60.0f);
    cc.move(world, {0, -0.05f});
    assert(cc.position.x > 1.2f);
    const float prev_x = cc.position.x;

    // Destroy the platform and reuse its identity slot with a distant decoy body.
    world.destroy_body(plat);
    auto &decoy = world.create_body().kinematic().at(100.0f, 0.0f).box(3.0f, 0.25f).build();
    (void)decoy;
    world.step(1.0f / 60.0f);

    // Must NOT dereference the destroyed platform or follow the reused slot's decoy.
    auto r2 = cc.move(world, {0.0f, -0.1f});
    assert(!r2.grounded && r2.ground_body == nullptr);
    assert(cc.ground_body == nullptr && !cc.ground_body_id.valid());
    assert(std::abs(cc.position.x - prev_x) < 0.05f);
}

void case_char2d_one_way_platform() {
    World world;
    auto &plat = world.create_body().static_body().at(0, 2.0f).box(4.0f, 0.1f).build();
    auto cc = CharacterController2D::create().at(0, 0.8f).capsule(0.3f, 1.2f).build();
    cc.is_one_way = [&](const Body &b, const Fixture *) { return &b == &plat; };
    cc.move(world, {0.0f, 2.5f});
    assert(cc.position.y > 3.0f);
    auto r = cc.move(world, {0.0f, -1.5f});
    assert(r.grounded && r.ground_body == &plat);
    assert(cc.position.y > 2.5f);
}

void case_char2d_crouch_resize() {
    World world;
    world.create_body().static_body().at(0, -0.5f).box(10, 0.5f).build();
    world.create_body().static_body().at(0, 1.35f).box(10, 0.1f).build();
    auto cc = CharacterController2D::create().at(0, 0.6f).capsule(0.25f, 1.0f).build();
    assert(cc.try_resize(world, 0.15f));
    assert(!cc.try_resize(world, 0.6f));
}

void case_char2d_penetration_recovery() {
    World world;
    world.create_body().static_body().at(0, 0).box(1.0f, 1.0f).build();
    auto cc = CharacterController2D::create().at(0.85f, 0.0f).capsule(0.3f, 1.0f).build();
    auto r = cc.move(world, {0.0f, 0.0f});
    assert(r.recovered_penetration);
    assert(cc.position.x > 1.1f);
}

void case_char2d_dynamic_push() {
    World world;
    world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    auto &crate = world.create_body().dynamic().at(1.2f, 0.5f).box(0.45f, 0.45f).mass(2.0f).build();
    auto cc = CharacterController2D::create().at(0.0f, 0.72f).capsule(0.3f, 1.4f).push_strength(8.0f).build();
    cc.move(world, {1.5f, 0.0f});
    assert(crate.velocity.x > 0.5f);
}

void case_tilemap_greedy_merge() {
    TilemapCollider2D map(4, 3, {1.0f, 1.0f});
    for (int x = 0; x < 4; ++x)
        map.set_tile(x, 0, true);
    map.set_tile(0, 1, true);
    map.set_tile(1, 1, true);
    auto rects = map.merged_rectangles();
    assert(rects.size() == 2);
}

void case_tilemap_world_build() {
    World world;
    TilemapCollider2D map(6, 2, {1.0f, 1.0f});
    for (int x = 0; x < 6; ++x)
        map.set_tile(x, 0, true);
    auto &body = map.build(world);
    assert(body.fixtures.size() == 1);
    auto &ball = world.create_body().dynamic().at(2.5f, 3.0f).circle(0.4f).build();
    for (int i = 0; i < 90; ++i)
        world.step(1.0f / 60.0f);
    assert(ball.transform.position.y > 1.2f && ball.transform.position.y < 1.6f);
}

void case_effector_platform_one_way() {
    World world;
    auto &plat = world.create_body().static_body().at(0, 1.0f).box(4.0f, 0.1f).build();
    auto &jumper = world.create_body().dynamic().at(0, 0.0f).circle(0.3f).velocity(0, 10.0f).build();
    PlatformEffector2D eff{};
    eff.platform = &plat;
    world.on_pre_solve = [&](World::PreSolveContact &c) { eff.apply_pre_solve(c); };
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(jumper.transform.position.y > 1.3f); // Passed upward through one-way platform
}

void case_effector_surface_conveyor() {
    World world;
    auto &belt = world.create_body().static_body().at(0, -0.5f).box(10.0f, 0.5f).build();
    auto &box = world.create_body().dynamic().at(0, 0.5f).box(0.4f, 0.4f).build();
    SurfaceEffector2D conveyor{};
    conveyor.surface = &belt;
    conveyor.speed = 4.0f;
    for (int i = 0; i < 60; ++i) {
        world.step(1.0f / 60.0f);
        conveyor.apply(world, 1.0f / 60.0f);
    }
    assert(box.velocity.x > 1.0f);
}

void case_effector_area_wind() {
    World world;
    world.mutable_config().gravity = {0, 0};
    auto &ball = world.create_body().dynamic().at(0, 0).circle(0.4f).build();
    AreaEffector2D area{};
    area.bounds = {{-5, -5}, {5, 5}};
    area.force_direction = {1.0f, 0.0f};
    area.force_magnitude = 15.0f;
    for (int i = 0; i < 20; ++i) {
        area.apply(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(ball.velocity.x > 2.0f);
}

void case_effector_point_attractor() {
    World world;
    world.mutable_config().gravity = {0, 0};
    auto &ball = world.create_body().dynamic().at(3.0f, 0.0f).circle(0.3f).build();
    PointEffector2D magnet{};
    magnet.center = {0, 0};
    magnet.radius = 6.0f;
    magnet.force_magnitude = 20.0f; // positive attracts
    for (int i = 0; i < 30; ++i) {
        magnet.apply(world);
        world.step(1.0f / 60.0f);
    }
    assert(ball.transform.position.x < 2.5f);
}

void case_effector_buoyancy_float() {
    World world;
    auto &crate = world.create_body().dynamic().at(0, -1.0f).box(0.5f, 0.5f).mass(1.0f).build();
    crate.material.density = 0.5f;
    BuoyancyEffector2D water{};
    water.bounds = {{-10, -5}, {10, 0}};
    water.fluid_density = 1.2f;
    water.linear_drag = 4.0f;
    for (int i = 0; i < 180; ++i) {
        water.apply(world, world.config().gravity);
        world.step(1.0f / 60.0f);
    }
    assert(crate.transform.position.y > -0.4f && crate.transform.position.y < 0.8f);
}

void case_queries_2d_non_alloc_and_casts() {
    World world;
    world.create_body().static_body().at(3, 0).box(0.5f, 0.5f).build();
    world.create_body().static_body().at(6, 0).circle(0.5f).build();
    world.step(1.0f / 60.0f);

    assert(raycast_any(world, {0, 0}, {1, 0}, 10.0f));
    assert(!raycast_any(world, {0, 5}, {1, 0}, 10.0f));

    std::array<RaycastHit, 1> small_buf{};
    auto res = raycast_all(world, {0, 0}, {1, 0}, 10.0f, std::span{small_buf});
    assert(res.count == 1 && res.overflow);

    auto cc = circle_cast(world, {0, 0}, 0.25f, {10, 0}, 1.0f);
    assert(cc && cc->fraction < 0.3f);
    auto bc = box_cast(world, {0.25f, 0.25f}, {{0, 0}, 0}, {10, 0}, 1.0f);
    assert(bc && bc->fraction < 0.3f);
    auto capc = capsule_cast(world, 0.2f, 0.2f, {{0, 0}, 0}, {10, 0}, 1.0f);
    assert(capc && capc->fraction < 0.3f);

    std::array<Body *, 4> ov_buf{};
    auto ov = overlap_shape_non_alloc(world, Circle{1.0f}, {{3, 0}, 0}, std::span{ov_buf});
    assert(ov.count == 1 && !ov.overflow);

    auto dist = distance_query(world, {0, 0});
    assert(dist && approx(dist->distance, 2.5f, 0.05f));
}

void case_breakable_joint_2d() {
    World world;
    auto &anchor = world.create_body().static_body().at(0, 5).circle(0.2f).build();
    auto &heavy = world.create_body().dynamic().at(0, 3).circle(0.5f).mass(50.0f).build();
    auto &joint = world.add_distance_joint(anchor, heavy, 2.0f);
    joint.break_force = 100.0f;
    int break_events = 0;
    world.on_joint_break = [&](const World::JointBreakEvent &ev) {
        ++break_events;
        assert(ev.joint == &joint);
    };
    for (int i = 0; i < 15; ++i)
        world.step(1.0f / 60.0f);
    assert(break_events == 1);
    assert(world.joint_count() == 0);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"material_combine_all_modes", case_material_combine_all_modes},
        {"material_ice_low_friction", case_material_ice_low_friction},
        {"collision_matrix_layers", case_collision_matrix_layers},
        {"collision_matrix_pair_ignore", case_collision_matrix_pair_ignore},
        {"query_filter_builder", case_query_filter_builder},
        {"char2d_ground_and_walk", case_char2d_ground_and_walk},
        {"char2d_slope_limit", case_char2d_slope_limit},
        {"char2d_step_climb", case_char2d_step_climb},
        {"char2d_moving_platform", case_char2d_moving_platform},
        {"char2d_destroyed_moving_platform", case_char2d_destroyed_moving_platform},
        {"char2d_one_way_platform", case_char2d_one_way_platform},
        {"char2d_crouch_resize", case_char2d_crouch_resize},
        {"char2d_penetration_recovery", case_char2d_penetration_recovery},
        {"char2d_dynamic_push", case_char2d_dynamic_push},
        {"tilemap_greedy_merge", case_tilemap_greedy_merge},
        {"tilemap_world_build", case_tilemap_world_build},
        {"effector_platform_one_way", case_effector_platform_one_way},
        {"effector_surface_conveyor", case_effector_surface_conveyor},
        {"effector_area_wind", case_effector_area_wind},
        {"effector_point_attractor", case_effector_point_attractor},
        {"effector_buoyancy_float", case_effector_buoyancy_float},
        {"queries_2d_non_alloc_and_casts", case_queries_2d_non_alloc_and_casts},
        {"breakable_joint_2d", case_breakable_joint_2d},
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
