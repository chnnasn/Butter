#include "butter/butter.h"
#include "butter/extensions/buoyancy/buoyancy.h"
#include "butter/extensions/constraints/custom_constraint.h"
#include "butter/extensions/ragdoll/ragdoll.h"
#include "butter/extensions/rope/rope.h"
#include "butter/extensions/vehicle/vehicle.h"
#include <cassert>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

using namespace butter;
using namespace butter::extensions;

namespace {

void case_buoyancy_3d_floating_box() {
    physics3d::World world;
    auto water = BuoyancyVolume3D::create().at(0, -2.5f, 0).box(15, 2.5f, 15).density(1000.0f).linear_drag(4.0f).build();
    auto &crate = world.create_body().dynamic().at(0, -1.5f, 0).box(0.5f, 0.5f, 0.5f).mass(400.0f).build();
    crate.material.density = 0.4f;
    for (int i = 0; i < 180; ++i) {
        water.apply(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(crate.transform.position.y > -0.4f && crate.transform.position.y < 0.8f);
}

void case_buoyancy_3d_flow_and_drag() {
    physics3d::World world;
    auto water = BuoyancyVolume3D::create().at(0, 0, 0).box(20, 5, 20).density(1000.0f).flow({4.0f, 0.0f, 0.0f}).build();
    auto &boat = world.create_body().dynamic().at(0, 0, 0).box(0.5f, 0.5f, 0.5f).mass(200.0f).build();
    for (int i = 0; i < 60; ++i) {
        water.apply(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(boat.velocity.x > 1.5f);
}

void case_wind_field_3d() {
    physics3d::World world;
    world.mutable_config().gravity = {0, 0, 0};
    auto &ball = world.create_body().dynamic().at(0, 0, 0).sphere(0.4f).mass(1.0f).build();
    WindField3D wind{};
    wind.direction = {1, 0, 0};
    wind.strength = 12.0f;
    for (int i = 0; i < 30; ++i) {
        wind.apply(world, i * (1.0f / 60.0f));
        world.step(1.0f / 60.0f);
    }
    assert(ball.velocity.x > 3.0f);
}

void case_area_gravity_3d_radial() {
    physics3d::World world;
    world.mutable_config().gravity = {0, 0, 0};
    auto &b = world.create_body().dynamic().at(4, 0, 0).sphere(0.3f).build();
    AreaGravity3D well{};
    well.center = {0, 0, 0};
    well.radius = 8.0f;
    well.radial = true;
    well.radial_acceleration = -15.0f;
    for (int i = 0; i < 30; ++i) {
        well.apply(world);
        world.step(1.0f / 60.0f);
    }
    assert(b.transform.position.x < 3.0f);
}

void case_explosion_3d_falloff() {
    physics3d::World world;
    world.mutable_config().gravity = {0, 0, 0};
    auto &near_b = world.create_body().dynamic().at(1.0f, 0, 0).sphere(0.3f).build();
    auto &far_b = world.create_body().dynamic().at(4.0f, 0, 0).sphere(0.3f).build();
    auto &out_b = world.create_body().dynamic().at(9.0f, 0, 0).sphere(0.3f).build();
    const std::size_t hit = apply_explosion_3d(world, {0, 0, 0}, 6.0f, 20.0f, 0.25f);
    assert(hit == 2);
    assert(near_b.velocity.length() > far_b.velocity.length());
    assert(out_b.velocity.length() < 1e-5f);
}

void case_rope_2d_hang_and_settle() {
    auto rope = Rope2D::create_line({0, 5}, {2, 5}, 8, 2.0f, true, false);
    for (int i = 0; i < 120; ++i)
        rope.step(1.0f / 60.0f);
    assert(rope.particles.back().position.y < 3.5f);
    assert(std::abs(rope.particles.front().position.y - 5.0f) < 1e-5f);
}

void case_rope_2d_attach_dynamic() {
    physics2d::World world;
    auto &weight = world.create_body().dynamic().at(0, 3).circle(0.3f).mass(2.0f).build();
    auto rope = Rope2D::create_line({0, 5}, {0, 3}, 6, 1.0f, true, false);
    rope.attach(rope.particles.size() - 1, weight);
    for (int i = 0; i < 60; ++i) {
        world.step(1.0f / 60.0f);
        rope.step(1.0f / 60.0f, &world);
    }
    assert(weight.transform.position.y > 2.2f); // Held up by rope instead of free falling
}

void case_rope_2d_tension_break() {
    Rope2D::Config cfg{};
    cfg.max_tension = 5.0f;
    auto rope = Rope2D::create_line({0, 5}, {0, 2}, 4, 20.0f, true, false, cfg);
    int broken_callbacks = 0;
    rope.on_break = [&](std::size_t, float) { ++broken_callbacks; };
    rope.particles.back().position.y -= 2.0f;
    rope.step(1.0f / 60.0f);
    assert(rope.broken_segment_count() >= 1 && broken_callbacks >= 1);
}

void case_rope_2d_reel_and_world_collide() {
    physics2d::World world;
    world.create_body().static_body().at(0, 0).box(10, 0.5f).build();
    Rope2D::Config cfg{};
    cfg.world_collision = true;
    auto rope = Rope2D::create_line({0, 2}, {0, 1}, 4, 1.0f, true, false, cfg);
    const float len0 = rope.total_rest_length();
    rope.reel(1.0f);
    assert(rope.total_rest_length() > len0 + 0.9f);
    for (int i = 0; i < 60; ++i)
        rope.step(1.0f / 60.0f, &world);
    assert(rope.particles.back().position.y >= 0.45f);
}

void case_rope_3d_hang_and_reel() {
    auto rope = Rope3D::create_line({0, 5, 0}, {2, 5, 0}, 8, 2.0f, true, false);
    for (int i = 0; i < 90; ++i)
        rope.step(1.0f / 60.0f);
    assert(rope.particles.back().position.y < 3.6f);
    const float before = rope.total_rest_length();
    rope.reel(-0.4f);
    assert(rope.total_rest_length() < before);
}

void case_rope_3d_tension_break() {
    Rope3D::Config cfg{};
    cfg.max_tension = 5.0f;
    auto rope = Rope3D::create_line({0, 5, 0}, {0, 2, 0}, 4, 20.0f, true, false, cfg);
    rope.particles.back().position.y -= 2.5f;
    rope.step(1.0f / 60.0f);
    assert(rope.broken_segment_count() >= 1);
}

void case_ragdoll_3d_humanoid_build() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    auto rag = Ragdoll3D::create_humanoid(world, {0, 1.5f, 0}, 1.0f, 2u);
    assert(rag.bones.size() == 11);
    assert(!world.collision_matrix().can_collide(2u, 2u));
    for (int i = 0; i < 45; ++i) {
        rag.enforce_limits(1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(rag.bones[0].body->transform.position.y < 1.4f);
}

void case_ragdoll_3d_limits_and_hit() {
    physics3d::World world;
    world.mutable_config().gravity = {0, 0, 0};
    auto rag = Ragdoll3D::create_humanoid(world, {0, 1.5f, 0});
    rag.apply_hit_impulse(2, {15.0f, 0.0f, 0.0f}, rag.bones[2].body->transform.position, 0.3f);
    assert(rag.bones[2].body->velocity.x > 1.0f);
    assert(rag.bones[1].body->velocity.x > 0.1f);
}

void case_ragdoll_3d_active_blend() {
    physics3d::World world;
    auto rag = Ragdoll3D::create_humanoid(world, {0, 2.0f, 0});
    std::vector<math::Transform> target_poses;
    for (const auto &b : rag.bones)
        target_poses.push_back(b.body->transform);
    rag.set_bone_kinematic(0, true);
    for (int i = 0; i < 30; ++i) {
        rag.blend_to_pose(target_poses, 80.0f, 30.0f, 0.4f, 1.0f);
        world.step(1.0f / 60.0f);
    }
    assert(std::abs(rag.bones[2].body->transform.position.y - target_poses[2].position.y) < 0.6f);
}

void case_vehicle_3d_raycast_suspension() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(100, 0.5f, 100).build();
    auto &chassis = world.create_body().dynamic().at(0, 0.7f, 0).box(0.9f, 0.35f, 2.0f).mass(1200.0f).build();
    auto car = RaycastVehicle3D::create_four_wheel(chassis);
    for (int i = 0; i < 90; ++i) {
        car.step(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    int grounded = 0;
    for (const auto &ws : car.wheel_states)
        if (ws.grounded)
            ++grounded;
    assert(grounded == 4);
    assert(chassis.transform.position.y > 0.3f && chassis.transform.position.y < 1.2f);
}

void case_vehicle_3d_drive_steer_brake() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(200, 0.5f, 200).build();
    auto &chassis = world.create_body().dynamic().at(0, 0.65f, 0).box(0.9f, 0.35f, 2.0f).mass(1200.0f).build();
    auto car = RaycastVehicle3D::create_four_wheel(chassis);
    car.set_controls(1.0f, 0.0f, 0.25f, false);
    for (int i = 0; i < 120; ++i) {
        car.step(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    const float peak_speed = car.forward_speed();
    assert(peak_speed > 3.0f);
    assert(std::abs(chassis.transform.position.x) > 0.1f); // steered off straight line
    car.set_controls(0.0f, 1.0f, 0.0f, true);
    for (int i = 0; i < 60; ++i) {
        car.step(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(car.forward_speed() < peak_speed * 0.6f);
}

void case_vehicle_3d_shapecast_and_gears() {
    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(200, 0.5f, 200).build();
    auto &chassis = world.create_body().dynamic().at(0, 0.65f, 0).box(0.9f, 0.35f, 2.0f).mass(1200.0f).build();
    auto car = RaycastVehicle3D::create_four_wheel(chassis);
    car.query_mode = WheelQueryMode::ShapeCast;
    car.differential = DifferentialType::Open;
    car.set_controls(1.0f, 0.0f, 0.0f, false);
    for (int i = 0; i < 90; ++i) {
        car.step(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }
    assert(car.forward_speed() > 2.0f);
    assert(car.engine_rpm >= car.transmission.idle_rpm);
}

void case_custom_constraints_gear_cone_motor() {
    physics2d::World w2;
    auto &g1 = w2.create_body().dynamic().at(0, 0).circle(0.5f).build();
    auto &g2 = w2.create_body().dynamic().at(2, 0).circle(0.5f).build();
    g1.angular_velocity = 4.0f;
    CustomConstraintSolver2D s2;
    s2.add(std::make_shared<GearConstraint2D>(g1, g2, 1.0f));
    s2.solve(1.0f / 60.0f, 4);
    assert(std::abs(g1.angular_velocity + g2.angular_velocity) < 0.05f);

    physics3d::World w3;
    auto &a = w3.create_body().static_body().at(0, 0, 0).box(0.5f, 0.5f, 0.5f).build();
    auto &b = w3.create_body().dynamic().at(0, 1, 0).box(0.5f, 0.5f, 0.5f).build();
    CustomConstraintSolver3D s3;
    s3.add(std::make_shared<MotorConstraint3D>(a, b, math::Vec3{0, 1, 0}, 6.0f, 200.0f));
    s3.add(std::make_shared<ConeTwistConstraint3D>(a, b, 1.2f, 1.0f));
    s3.solve(1.0f / 60.0f, 4);
    assert(b.angular_velocity.y > 1.0f);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"buoyancy_3d_floating_box", case_buoyancy_3d_floating_box},
        {"buoyancy_3d_flow_and_drag", case_buoyancy_3d_flow_and_drag},
        {"wind_field_3d", case_wind_field_3d},
        {"area_gravity_3d_radial", case_area_gravity_3d_radial},
        {"explosion_3d_falloff", case_explosion_3d_falloff},
        {"rope_2d_hang_and_settle", case_rope_2d_hang_and_settle},
        {"rope_2d_attach_dynamic", case_rope_2d_attach_dynamic},
        {"rope_2d_tension_break", case_rope_2d_tension_break},
        {"rope_2d_reel_and_world_collide", case_rope_2d_reel_and_world_collide},
        {"rope_3d_hang_and_reel", case_rope_3d_hang_and_reel},
        {"rope_3d_tension_break", case_rope_3d_tension_break},
        {"ragdoll_3d_humanoid_build", case_ragdoll_3d_humanoid_build},
        {"ragdoll_3d_limits_and_hit", case_ragdoll_3d_limits_and_hit},
        {"ragdoll_3d_active_blend", case_ragdoll_3d_active_blend},
        {"vehicle_3d_raycast_suspension", case_vehicle_3d_raycast_suspension},
        {"vehicle_3d_drive_steer_brake", case_vehicle_3d_drive_steer_brake},
        {"vehicle_3d_shapecast_and_gears", case_vehicle_3d_shapecast_and_gears},
        {"custom_constraints_gear_cone_motor", case_custom_constraints_gear_cone_motor},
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
