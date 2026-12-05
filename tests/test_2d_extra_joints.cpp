#include <butter/physics2d/butter2d.h>

#include <cassert>
#include <cmath>
#include <iostream>

using namespace butter::physics2d;

static void test_prismatic_slider_limits_and_motor() {
    World::Config cfg;
    cfg.gravity = {0.0f, -9.81f};
    World world(cfg);

    auto &rail = world.create_body().static_body().at(0.0f, 5.0f).box(0.5f, 0.5f).build();
    auto &slider = world.create_body().dynamic().at(0.0f, 5.0f).box(0.5f, 0.5f).mass(2.0f).build();

    auto &joint = world.add_prismatic_joint_at(rail, slider, {0.0f, 5.0f}, {1.0f, 0.0f});
    joint.limit(-2.0f, 3.0f).motor(4.0f, 50.0f);

    for (int f = 0; f < 180; ++f) {
        world.step(1.0f / 60.0f);
        // Must remain locked on horizontal rail (y ~ 5.0) with zero rotation
        assert(std::abs(slider.transform.position.y - 5.0f) < 0.05f);
        assert(std::abs(slider.transform.angle) < 0.05f);
    }
    // Motor drove slider to upper limit (+3.0)
    assert(std::abs(joint.translation() - 3.0f) < 0.05f);

    // Reverse motor to lower limit (-2.0)
    joint.motor(-4.0f, 50.0f);
    for (int f = 0; f < 180; ++f)
        world.step(1.0f / 60.0f);
    assert(std::abs(joint.translation() - (-2.0f)) < 0.05f);
    std::cout << "[PASS] prismatic_slider_limits_and_motor (t=" << joint.translation() << ")\n";
}

static void test_weld_rigid_and_soft() {
    // 1. Rigid weld: cantilever beam welded to static wall holds under gravity
    {
        World::Config cfg;
        cfg.gravity = {0.0f, -9.81f};
        cfg.solver_iterations = 12;
        World world(cfg);

        auto &wall = world.create_body().static_body().at(0.0f, 5.0f).box(0.5f, 0.5f).build();
        auto &beam = world.create_body().dynamic().at(1.0f, 5.0f).box(0.5f, 0.2f).mass(1.0f).build();
        world.add_weld_joint_at(wall, beam, {0.5f, 5.0f});

        for (int f = 0; f < 120; ++f)
            world.step(1.0f / 60.0f);
        assert(std::abs(beam.transform.position.x - 1.0f) < 0.05f);
        assert(std::abs(beam.transform.position.y - 5.0f) < 0.05f);
        assert(std::abs(beam.transform.angle) < 0.05f);
    }

    // 2. Soft weld: flexes under gravity and settles at a finite damped angle
    {
        World::Config cfg;
        cfg.gravity = {0.0f, -9.81f};
        World world(cfg);

        auto &wall = world.create_body().static_body().at(0.0f, 5.0f).box(0.5f, 0.5f).build();
        auto &beam = world.create_body().dynamic().at(1.0f, 5.0f).box(0.5f, 0.2f).mass(1.0f).build();
        world.add_weld_joint_at(wall, beam, {0.5f, 5.0f}).softness(3.0f, 0.8f);

        for (int f = 0; f < 180; ++f)
            world.step(1.0f / 60.0f);
        // Should droop noticeably (< -0.02 rad) but not collapse (> -0.6 rad)
        assert(beam.transform.angle < -0.02f && beam.transform.angle > -0.6f);
        assert(std::abs(beam.angular_velocity) < 0.2f);
    }
    std::cout << "[PASS] weld_rigid_and_soft\n";
}

static void test_wheel_suspension_and_motor() {
    World::Config cfg;
    cfg.gravity = {0.0f, -9.81f};
    World world(cfg);

    world.create_body().static_body().at(0.0f, -1.0f).box(200.0f, 1.0f).friction(1.0f).build();
    auto &chassis = world.create_body().dynamic().at(0.0f, 2.0f).box(1.5f, 0.4f).mass(4.0f).build();
    auto &w_rear = world.create_body().dynamic().at(-1.0f, 1.2f).circle(0.45f)
                       .mass(1.0f).friction(1.0f).build();
    auto &w_front = world.create_body().dynamic().at(1.0f, 1.2f).circle(0.45f)
                        .mass(1.0f).friction(1.0f).build();

    auto &j_rear = world.add_wheel_joint_at(chassis, w_rear, {-1.0f, 1.2f}, {0.0f, 1.0f});
    j_rear.suspension(5.0f, 0.7f).limit(-0.3f, 0.3f).motor(-15.0f, 25.0f);

    auto &j_front = world.add_wheel_joint_at(chassis, w_front, {1.0f, 1.2f}, {0.0f, 1.0f});
    j_front.suspension(5.0f, 0.7f).limit(-0.3f, 0.3f);

    for (int f = 0; f < 180; ++f)
        world.step(1.0f / 60.0f);

    // Negative angular motor speed rolls wheels clockwise -> vehicle drives in +X!
    assert(chassis.transform.position.x > 4.0f);
    // Suspension keeps chassis above ground (y > 0.7) and upright
    assert(chassis.transform.position.y > 0.7f && chassis.transform.position.y < 2.2f);
    assert(std::abs(chassis.transform.angle) < 0.3f);
    std::cout << "[PASS] wheel_suspension_and_motor (chassis_x=" << chassis.transform.position.x
              << ", y=" << chassis.transform.position.y << ")\n";
}

int main() {
    test_prismatic_slider_limits_and_motor();
    test_weld_rigid_and_soft();
    test_wheel_suspension_and_motor();
    std::cout << "All extra joint tests passed.\n";
    return 0;
}
