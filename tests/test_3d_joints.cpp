#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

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

static void test_loaded_chain(bool hinge) {
    World world;
    Body *previous = &world.create_body().static_body().at(0, 25, 0).sphere(0.1f).build();
    std::vector<Body *> chain{previous};
    for (int i = 1; i <= 24; ++i) {
        Body &link = world.create_body().at(0, float(25 - i), 0).sphere(0.15f)
            .mass(i == 24 ? 5.0f : 1.0f).build();
        const Vec3 pivot{0, 25.5f - float(i), 0};
        if (hinge) world.add_hinge_joint_at(*previous, link, pivot);
        else world.add_ball_socket_joint_at(*previous, link, pivot);
        previous = &link;
        chain.push_back(previous);
    }
    previous->apply_impulse({1, 0, 0});
    for (int step = 0; step < 180; ++step) {
        world.step();
        for (std::size_t i = 1; i < chain.size(); ++i) {
            const Vec3 a = transform_point(chain[i - 1]->transform, {0, -0.5f, 0});
            const Vec3 b = transform_point(chain[i]->transform, {0, 0.5f, 0});
            assert((a - b).length() < 0.10f);
        }
    }
}

static void test_motor_and_limits() {
    World::Config cfg;
    cfg.gravity = {};
    World w(cfg);
    auto &a = w.create_body().static_body().build();
    auto &b = w.create_body().sphere(1).mass(2).damping(0, 0).build();
    auto &j = w.add_hinge_joint_at(a, b, {});
    j.enable_motor = j.enable_limit = true;
    j.motor_speed = 8;
    j.max_motor_torque = 2;
    j.upper_angle = 0.2f;
    j.lower_angle = -0.2f;
    bool limited = false;
    for (int i = 0; i < 180; ++i) {
        w.step();
        assert(std::abs(j.motor_impulse) <= j.max_motor_torque / 60 + 1.0e-6f);
        limited |= j.limit_impulse < -0.001f;
    }
    assert(limited && std::abs(j.angle() - j.upper_angle) < 0.03f);
    j.enable_motor = j.enable_limit = false;
    w.step();
    assert(j.motor_impulse == 0 && j.limit_impulse == 0);
}

static void test_swing_twist() {
    for (bool twist : {false, true}) {
        World::Config cfg;
        cfg.gravity = {};
        World w(cfg);
        auto &a = w.create_body().static_body().build();
        auto &b = w.create_body().sphere(0.25f).damping(0, 0).build();
        auto &j = w.add_ball_socket_joint_at(a, b, {});
        j.max_swing = 0.35f;
        j.min_twist = -0.25f;
        j.max_twist = 0.25f;
        j.angular_damping = 0.5f;
        b.angular_velocity = twist ? Vec3{-3, 0, 0} : Vec3{0, 0, 3};
        float peak = 0;
        for (int i = 0; i < 180; ++i) {
            w.step();
            peak = std::max(peak, quat_angle_between(a.transform.rotation, b.transform.rotation));
        }
        const float limit = twist ? 0.25f : 0.35f;
        assert(peak >= limit && peak <= limit + 0.06f);
    }
}

int main() {
    test_loaded_chain(false);
    test_loaded_chain(true);
    test_motor_and_limits();
    test_swing_twist();
    test_joints_all_types();
}
