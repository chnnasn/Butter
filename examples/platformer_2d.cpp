#include "butter/butter.h"
#include <iostream>

int main() {
    using namespace butter::physics2d;

    World world;
    // Build merged tilemap ground and stairs.
    TilemapCollider2D map(20, 4, {1.0f, 1.0f}, {-10.0f, -1.0f});
    for (int x = 0; x < 20; ++x) map.set_tile(x, 0, true);
    map.set_tile(12, 1, true);
    map.set_tile(13, 1, true);
    auto &terrain = map.build(world);

    // One-way platform above the floor.
    auto &one_way = world.create_body().static_body().at(0.0f, 2.2f).box(3.0f, 0.1f).build();
    auto cc = CharacterController2D::create().at(-2.0f, 1.5f).capsule(0.3f, 1.4f).step_height(0.35f).build();
    cc.is_one_way = [&](const Body &b, const Fixture *) { return &b == &one_way; };

    float vy = 0.0f;
    for (int frame = 0; frame < 90; ++frame) {
        if (frame == 25) vy = 9.0f; // Jump up through one-way platform
        vy -= 9.81f * (1.0f / 60.0f);
        auto res = cc.move(world, {0.06f, vy * (1.0f / 60.0f)});
        if (res.grounded && vy < 0.0f) vy = 0.0f;
        world.step(1.0f / 60.0f);
    }

    std::cout << "[Platformer 2D] merged tile fixtures=" << terrain.fixtures.size()
              << " final_pos=(" << cc.position.x << ", " << cc.position.y << ")\n";
    return 0;
}
