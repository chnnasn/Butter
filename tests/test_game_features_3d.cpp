#include "butter/butter.h"
#include <array>
#include <cassert>
#include <cmath>
#include <string>
#include <vector>

using namespace butter;
using namespace butter::physics3d;

namespace {

bool approx(float a, float b, float eps = 1e-4f) { return std::abs(a - b) <= eps; }

void case_material3d_combine_modes() {
    World world;
    auto ice = Material{}.set_friction(0.01f).set_friction_combine(CombineMode::Minimum);
    auto &floor = world.create_body().static_body().at(0, -0.5f, 0).box(30, 0.5f, 30).build();
    floor.material = ice;
    auto &crate = world.create_body().dynamic().at(0, 0.5f, 0).box(0.5f, 0.5f, 0.5f).build();
    crate.velocity = {5.0f, 0.0f, 0.0f};
    crate.material = Material{}.set_friction(0.8f);
    for (int i = 0; i < 60; ++i)
        world.step(1.0f / 60.0f);
    assert(crate.velocity.x > 4.2f);
}

void case_collision_matrix_3d() {
    World world;
    world.mutable_config().gravity = {0, 0, 0};
    world.collision_matrix().disable(3, 3);
    world.enable_collision_matrix_filter();
    auto &a = world.create_body().dynamic().at(0, 0, 0).sphere(0.6f).collision_filter(1u << 3, 0xFFFFFFFFu).build();
    auto &b = world.create_body().dynamic().at(0.4f, 0, 0).sphere(0.6f).collision_filter(1u << 3, 0xFFFFFFFFu).build();
    for (int i = 0; i < 10; ++i)
        world.step(1.0f / 60.0f);
    assert(approx(a.transform.position.x, 0.0f) && approx(b.transform.position.x, 0.4f));
}

void case_static_bvh3d_vs_dynamic_tree() {
    DynamicTree tree;
    StaticBvh3D bvh;
    std::vector<StaticBvh3D::Leaf> leaves;
    for (std::uint32_t i = 0; i < 64; ++i) {
        const float x = static_cast<float>(i % 8) * 2.0f;
        const float z = static_cast<float>(i / 8) * 2.0f;
        const AABB box{{x - 0.5f, -0.5f, z - 0.5f}, {x + 0.5f, 0.5f, z + 0.5f}};
        tree.create_proxy(box, i, 0.0f);
        leaves.push_back({box, {x, 0.0f, z}, i, 0xffffffffu});
    }
    bvh.build(std::move(leaves));
    const AABB q{{1.0f, -1.0f, 1.0f}, {5.0f, 1.0f, 5.0f}};
    std::vector<std::uint32_t> r1, r2;
    tree.query(q, [&](std::uint32_t id) { r1.push_back(id); });
    bvh.query(q, [&](std::uint32_t body, std::uint32_t) { r2.push_back(body); });
    std::sort(r1.begin(), r1.end());
    std::sort(r2.begin(), r2.end());
    assert(r1 == r2 && !r1.empty());
}

void case_char3d_builder_and_ground() {
    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    auto cc = CharacterController::create().at(0, 1.5f, 0).capsule(0.35f, 1.8f).step_height(0.35f).max_slope(45.0f).build();
    CharacterController::Result r{};
    for (int i = 0; i < 20; ++i)
        r = cc.move(world, {0.1f, -0.2f, 0.05f});
    assert(r.grounded);
    assert(cc.position.x > 1.5f);
}

void case_char3d_slope_and_step() {
    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    world.create_body().static_body().at(3.0f, 0.1f, 0).box(2.0f, 0.1f, 4.0f).build();
    auto cc = CharacterController::create().at(0.5f, 0.92f, 0).capsule(0.35f, 1.8f).step_height(0.35f).build();
    bool stepped = false;
    for (int i = 0; i < 15; ++i) {
        auto r = cc.move(world, {0.15f, -0.05f, 0.0f});
        stepped = stepped || r.stepped;
    }
    assert(stepped || cc.position.y > 1.05f);
}

void case_char3d_moving_platform() {
    World world;
    auto &plat = world.create_body().kinematic().at(0, 0, 0).box(3.0f, 0.25f, 3.0f).build();
    auto cc = CharacterController::create().at(0, 1.3f, 0).capsule(0.35f, 1.8f).build();
    auto r1 = cc.move(world, {0, -0.3f, 0});
    assert(r1.grounded && r1.ground_body == &plat);
    plat.transform.position.x += 1.2f;
    world.step(1.0f / 60.0f);
    cc.move(world, {0, -0.05f, 0});
    assert(cc.position.x > 1.0f);
}

void case_char3d_destroyed_moving_platform() {
    World world;
    auto &plat = world.create_body().kinematic().at(0, 0, 0).box(3.0f, 0.25f, 3.0f).build();
    auto cc = CharacterController::create().at(0, 1.3f, 0).capsule(0.35f, 1.8f).build();
    auto r1 = cc.move(world, {0, -0.3f, 0});
    assert(r1.grounded && r1.ground_body == &plat && cc.ground_body_id == world.id(plat));

    plat.transform.position.x += 1.2f;
    world.step(1.0f / 60.0f);
    cc.move(world, {0, -0.05f, 0});
    assert(cc.position.x > 1.0f);
    const float prev_x = cc.position.x;

    // Destroy the platform and reuse its identity slot with a distant decoy body.
    world.destroy_body(plat);
    auto &decoy = world.create_body().kinematic().at(100.0f, 0.0f, 0.0f).box(3.0f, 0.25f, 3.0f).build();
    (void)decoy;
    world.step(1.0f / 60.0f);

    // Must NOT dereference the destroyed platform or follow the reused slot's decoy.
    auto r2 = cc.move(world, {0.0f, -0.1f, 0.0f});
    assert(!r2.grounded && r2.ground_body == nullptr);
    assert(cc.ground_body == nullptr && !cc.ground_body_id.valid());
    assert(std::abs(cc.position.x - prev_x) < 0.05f);
}

void case_char3d_penetration_recovery() {
    World world;
    world.create_body().static_body().at(0, 0, 0).box(1.0f, 1.0f, 1.0f).build();
    auto cc = CharacterController::create().at(0.85f, 0, 0).capsule(0.35f, 1.5f).build();
    auto r = cc.move(world, {0, 0, 0});
    assert(r.recovered_penetration);
    assert(cc.position.x > 1.15f);
}

void case_char3d_dynamic_push() {
    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    auto &crate = world.create_body().dynamic().at(1.2f, 0.5f, 0).box(0.45f, 0.45f, 0.45f).mass(2.0f).build();
    auto cc = CharacterController::create().at(0, 0.92f, 0).capsule(0.35f, 1.8f).push_strength(8.0f).build();
    cc.move(world, {1.5f, 0, 0});
    assert(crate.velocity.x > 0.5f);
}

void case_char3d_crouch_resize() {
    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    world.create_body().static_body().at(0, 1.4f, 0).box(10, 0.1f, 10).build();
    auto cc = CharacterController::create().at(0, 0.7f, 0).capsule(0.3f, 1.2f).build();
    assert(cc.try_resize(world, 0.15f));
    assert(!cc.try_resize(world, 0.65f));
}

void case_char3d_custom_up_gravity() {
    World world;
    world.create_body().static_body().at(-0.5f, 0, 0).box(0.5f, 20, 20).build();
    auto cc = CharacterController::create().at(1.2f, 0, 0).capsule(0.35f, 1.4f).up({1, 0, 0}).build();
    auto r = cc.move(world, {-1.0f, 0.2f, 0});
    assert(r.grounded);
}

void case_char3d_climbing_mode() {
    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    auto cc = CharacterController::create().at(0, 1.0f, 0).capsule(0.35f, 1.6f).build();
    cc.climbing = true;
    auto r = cc.move(world, {0, 1.5f, 0});
    assert(!r.grounded);
    assert(cc.position.y > 2.4f);
}

void case_char3d_pair_resolution() {
    auto a = CharacterController::create().at(0, 1, 0).capsule(0.4f, 1.6f).build();
    auto b = CharacterController::create().at(0.3f, 1, 0).capsule(0.4f, 1.6f).build();
    assert(CharacterController::resolve_character_pair(a, b));
    assert(b.position.x - a.position.x >= 0.79f);
}

void case_query3d_raycast_any() {
    World world;
    world.create_body().static_body().at(4, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    assert(raycast_any(world, {0, 0, 0}, {1, 0, 0}, 10.0f));
    assert(!raycast_any(world, {0, 5, 0}, {1, 0, 0}, 10.0f));
}

void case_query3d_raycast_all_non_alloc() {
    World world;
    world.create_body().static_body().at(3, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.create_body().static_body().at(6, 0, 0).sphere(0.5f).build();
    world.step(1.0f / 60.0f);
    std::array<RaycastHit, 1> buf{};
    auto res = raycast_all(world, {0, 0, 0}, {1, 0, 0}, 10.0f, std::span{buf});
    assert(res.count == 1 && res.overflow);
}

void case_query3d_sphere_cast() {
    World world;
    world.create_body().static_body().at(4, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    auto h = sphere_cast(world, {0, 0, 0}, 0.3f, {10, 0, 0}, 1.0f);
    assert(h && h->fraction < 0.35f);
}

void case_query3d_box_cast() {
    World world;
    world.create_body().static_body().at(4, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    auto h = box_cast(world, {0.3f, 0.3f, 0.3f}, {{0, 0, 0}, {}}, {10, 0, 0}, 1.0f);
    assert(h && h->fraction < 0.35f);
}

void case_query3d_capsule_cast() {
    World world;
    world.create_body().static_body().at(4, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    auto h = capsule_cast(world, 0.25f, 0.4f, {{0, 0, 0}, {}}, {10, 0, 0}, 1.0f);
    assert(h && h->fraction < 0.35f);
}

void case_query3d_overlap_non_alloc() {
    World world;
    world.create_body().static_body().at(2, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    std::array<Body *, 4> buf{};
    auto ov = overlap_shape_non_alloc(world, Sphere{1.0f}, {{2, 0, 0}, {}}, std::span{buf});
    assert(ov.count == 1 && !ov.overflow);
}

void case_query3d_distance_query() {
    World world;
    world.create_body().static_body().at(4, 0, 0).sphere(0.5f).build();
    world.step(1.0f / 60.0f);
    auto d = distance_query(world, {0, 0, 0});
    assert(d && approx(d->distance, 3.5f, 0.1f));
}

void case_breakable_joint_3d() {
    World world;
    auto &anchor = world.create_body().static_body().at(0, 5, 0).sphere(0.2f).build();
    auto &heavy = world.create_body().dynamic().at(0, 3, 0).sphere(0.5f).mass(50.0f).build();
    auto &joint = world.add_distance_joint(anchor, heavy, 2.0f);
    joint.break_force = 100.0f;
    int breaks = 0;
    world.on_joint_break = [&](const World::JointBreakEvent &ev) {
        ++breaks;
        assert(ev.joint == &joint);
    };
    for (int i = 0; i < 15; ++i)
        world.step(1.0f / 60.0f);
    assert(breaks == 1);
    assert(world.joint_count() == 0);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"material3d_combine_modes", case_material3d_combine_modes},
        {"collision_matrix_3d", case_collision_matrix_3d},
        {"static_bvh3d_vs_dynamic_tree", case_static_bvh3d_vs_dynamic_tree},
        {"char3d_builder_and_ground", case_char3d_builder_and_ground},
        {"char3d_slope_and_step", case_char3d_slope_and_step},
        {"char3d_moving_platform", case_char3d_moving_platform},
        {"char3d_destroyed_moving_platform", case_char3d_destroyed_moving_platform},
        {"char3d_penetration_recovery", case_char3d_penetration_recovery},
        {"char3d_dynamic_push", case_char3d_dynamic_push},
        {"char3d_crouch_resize", case_char3d_crouch_resize},
        {"char3d_custom_up_gravity", case_char3d_custom_up_gravity},
        {"char3d_climbing_mode", case_char3d_climbing_mode},
        {"char3d_pair_resolution", case_char3d_pair_resolution},
        {"query3d_raycast_any", case_query3d_raycast_any},
        {"query3d_raycast_all_non_alloc", case_query3d_raycast_all_non_alloc},
        {"query3d_sphere_cast", case_query3d_sphere_cast},
        {"query3d_box_cast", case_query3d_box_cast},
        {"query3d_capsule_cast", case_query3d_capsule_cast},
        {"query3d_overlap_non_alloc", case_query3d_overlap_non_alloc},
        {"query3d_distance_query", case_query3d_distance_query},
        {"breakable_joint_3d", case_breakable_joint_3d},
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
