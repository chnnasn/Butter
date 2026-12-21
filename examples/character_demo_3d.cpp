#include "butter/butter.h"
#include <iostream>

int main() {
    using namespace butter::physics3d;

    World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(30, 0.5f, 30).build();
    world.create_body().static_body().at(3.0f, 0.12f, 0).box(2.0f, 0.12f, 4.0f).build();
    auto &crate = world.create_body().dynamic().at(4.0f, 0.8f, 0).box(0.45f, 0.45f, 0.45f).mass(2.0f).build();

    auto character = CharacterController::create()
                         .at(0.0f, 1.5f, 0.0f)
                         .capsule(0.35f, 1.8f)
                         .step_height(0.35f)
                         .max_slope(45.0f)
                         .ground_snap(0.12f)
                         .push_strength(6.0f)
                         .build();

    bool stepped = false;
    for (int i = 0; i < 60; ++i) {
        auto res = character.move(world, {0.1f, -0.15f, 0.0f});
        stepped = stepped || res.stepped;
        world.step(1.0f / 60.0f);
    }

    std::cout << "[Character Demo 3D] pos=(" << character.position.x << ", " << character.position.y
              << ", " << character.position.z << ") stepped=" << stepped
              << " crate_x=" << crate.transform.position.x << "\n";
    return 0;
}
