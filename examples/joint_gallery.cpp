#include "butter/butter.h"
#include <iostream>

int main() {
    // 2D Joint Gallery: Hinge, Prismatic, Weld, Breakable Distance.
    butter::physics2d::World w2;
    auto &a2 = w2.create_body().static_body().at(0, 6).box(0.4f, 0.4f).build();
    auto &b2 = w2.create_body().dynamic().at(1.2f, 6).box(0.5f, 0.15f).build();
    w2.add_hinge_joint_at(a2, b2, {0.5f, 6.0f});

    auto &s2 = w2.create_body().static_body().at(4, 6).box(0.3f, 0.3f).build();
    auto &p2 = w2.create_body().dynamic().at(4, 5).box(0.3f, 0.3f).build();
    w2.add_prismatic_joint_at(s2, p2, {4.0f, 5.5f}, {0.0f, 1.0f});

    auto &ba = w2.create_body().static_body().at(8, 6).circle(0.2f).build();
    auto &bb = w2.create_body().dynamic().at(8, 4).circle(0.5f).mass(40.0f).build();
    auto &bj = w2.add_distance_joint(ba, bb, 2.0f);
    bj.break_force = 120.0f;
    int broken = 0;
    w2.on_joint_break = [&](const auto &) { ++broken; };

    for (int i = 0; i < 60; ++i) w2.step(1.0f / 60.0f);

    // 3D Joint Gallery: Ball-Socket, Hinge, Weld.
    butter::physics3d::World w3;
    auto &a3 = w3.create_body().static_body().at(0, 5, 0).sphere(0.2f).build();
    auto &b3 = w3.create_body().dynamic().at(1, 5, 0).box(0.4f, 0.15f, 0.15f).build();
    w3.add_ball_socket_joint_at(a3, b3, {0.5f, 5, 0});
    for (int i = 0; i < 60; ++i) w3.step(1.0f / 60.0f);

    std::cout << "[Joint Gallery] 2D joints remaining=" << w2.joint_count()
              << " broken=" << broken << " | 3D pendulum y=" << b3.transform.position.y << "\n";
    return 0;
}
