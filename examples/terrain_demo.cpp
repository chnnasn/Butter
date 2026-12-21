#include "butter/butter.h"
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    using namespace butter::physics3d;

    World world;
    constexpr int cols = 24, rows = 24;
    std::vector<float> heights(static_cast<std::size_t>(cols * rows));
    for (int z = 0; z < rows; ++z)
        for (int x = 0; x < cols; ++x)
            heights[static_cast<std::size_t>(z * cols + x)] = 0.6f * std::sin(x * 0.3f) * std::cos(z * 0.3f);

    world.create_body().static_body().at(-12.0f, 0.0f, -12.0f).heightfield(cols, rows, 1.0f, heights).build();

    std::vector<Body *> rocks;
    for (int i = 0; i < 12; ++i)
        rocks.push_back(&world.create_body().dynamic().at(-4.0f + (i % 4) * 2.5f, 4.0f, -3.0f + (i / 4) * 2.5f).sphere(0.4f).build());

    for (int i = 0; i < 120; ++i)
        world.step(1.0f / 60.0f);

    std::cout << "[Terrain Demo] 24x24 heightfield settled rock[0].y=" << rocks[0]->transform.position.y << "\n";
    return 0;
}
