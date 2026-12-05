#include <butter/butter.h>

#include <cmath>
#include <iostream>

using namespace butter::physics3d;

static int failures = 0;

static void check(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAIL: " << message << "\n";
        ++failures;
    }
}

int main() {
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};

        auto& body = world.create_body()
            .dynamic()
            .at(0, 0, 0)
            .mass(1.0f)
            .box(0.5f, 0.5f, 0.5f)
            .build();

        body.apply_impulse_at_point({0, 1, 0}, {0.5f, 0, 0});

        check(body.velocity.y > 0.0f, "apply_impulse_at_point changes linear velocity");
        check(body.angular_velocity.z > 0.0f, "apply_impulse_at_point changes angular velocity");
    }

    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        bool collided = false;
        world.on_pre_solve = [&](const World::PreSolveContact&) { collided = true; };

        auto& a = world.create_body().dynamic().at(0, 0, 0).sphere(0.5f).build();
        auto& b = world.create_body().dynamic().at(0, 0.5f, 0).sphere(0.5f).build();

        a.collision_group = 1;
        a.collision_mask = 0;
        b.collision_group = 2;
        b.collision_mask = 0;

        for (int i = 0; i < 2; ++i) world.step(1.0f / 60.0f);
        check(!collided, "collision filter blocks non-matching groups");

        collided = false;
        a.collision_mask = 0xFFFFFFFF;
        b.collision_mask = 0xFFFFFFFF;
        for (int i = 0; i < 2; ++i) world.step(1.0f / 60.0f);
        check(collided, "collision filter allows matching groups");
    }

    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};

        auto& body = world.create_body().dynamic().at(0, 0, 0).mass(1.0f).build();
        body.velocity = {10, 0, 0};
        body.linear_damping = 0.5f;

        world.step(1.0f / 60.0f);
        check(body.velocity.x < 10.0f, "linear damping reduces velocity");
    }

    {
        // World-space inverse inertia tensor must rotate with the body:
        // a slim X-aligned rod rotated 90 deg around Z becomes Y-aligned,
        // so its smallest inertia (largest inverse inertia) moves from X to Y.
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        auto& rod = world.create_body()
            .dynamic()
            .at(0, 0, 0)
            .mass(3.0f)
            .box(2.0f, 0.25f, 0.25f)
            .build();
        const Mat3 local_inv = rod.inverse_inertia;
        check(local_inv.m[0][0] > local_inv.m[1][1] * 10.0f,
              "local inverse inertia is largest along long rod axis X");

        rod.transform.rotation = Quat::from_axis_angle({0, 0, 1}, kPi * 0.5f);
        const Mat3 world_inv = rod.world_inverse_inertia_tensor();
        check(std::abs(world_inv.m[1][1] - local_inv.m[0][0]) < 1.0e-4f,
              "rotated rod moves largest inverse inertia to world Y");
        check(std::abs(world_inv.m[0][0] - local_inv.m[1][1]) < 1.0e-4f,
              "rotated rod moves smaller inverse inertia to world X");

        // Equal world-space torques along X and Y must spin faster around Y.
        rod.apply_torque({1.0f, 1.0f, 0.0f});
        world.step(1.0f / 60.0f);
        check(rod.angular_velocity.y > rod.angular_velocity.x * 10.0f,
              "torque integration uses rotated world inverse inertia tensor");
    }

    if (failures == 0) {
        std::cout << "test_features: OK\n";
        return 0;
    }
    std::cerr << "test_features: " << failures << " failure(s)\n";
    return 1;
}
