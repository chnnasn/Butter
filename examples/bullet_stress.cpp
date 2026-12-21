#include "butter/butter.h"
#include <iostream>
#include <vector>

int main() {
    // 2D high-speed CCD bullets against a thin wall.
    butter::physics2d::World w2;
    w2.create_body().static_body().at(12.0f, 0.0f).box(0.05f, 20.0f).build();
    std::vector<butter::physics2d::Body *> b2;
    for (int i = 0; i < 50; ++i)
        b2.push_back(&w2.create_body().dynamic().at(0.0f, -5.0f + i * 0.2f).circle(0.08f).velocity(250.0f, 0.0f).bullet(true).build());
    for (int s = 0; s < 10; ++s) w2.step(1.0f / 60.0f);
    int tunneled_2d = 0;
    for (auto *b : b2) if (b->transform.position.x > 12.1f) ++tunneled_2d;

    // 3D high-speed CCD bullets against a thin wall.
    butter::physics3d::World w3;
    w3.create_body().static_body().at(12.0f, 0.0f, 0.0f).box(0.05f, 20.0f, 20.0f).build();
    std::vector<butter::physics3d::Body *> b3;
    for (int i = 0; i < 30; ++i)
        b3.push_back(&w3.create_body().dynamic().at(0.0f, -3.0f + i * 0.2f, 0.0f).sphere(0.1f).velocity(220.0f, 0.0f, 0.0f).bullet(true).build());
    for (int s = 0; s < 10; ++s) w3.step(1.0f / 60.0f);
    int tunneled_3d = 0;
    for (auto *b : b3) if (b->transform.position.x > 12.1f) ++tunneled_3d;

    std::cout << "[Bullet Stress] 2D tunneled=" << tunneled_2d << "/50, 3D tunneled=" << tunneled_3d << "/30\n";
    return (tunneled_2d == 0 && tunneled_3d == 0) ? 0 : 1;
}
