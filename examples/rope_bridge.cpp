#include "butter/butter.h"
#include "butter/extensions/rope/rope.h"
#include <iostream>

int main() {
    using namespace butter;
    using namespace butter::extensions;

    physics3d::World world;
    auto &crate = world.create_body().dynamic().at(4.0f, 4.5f, 0.0f).box(0.4f, 0.4f, 0.4f).mass(5.0f).build();
    auto rope = Rope3D::create_line({0.0f, 5.0f, 0.0f}, {8.0f, 5.0f, 0.0f}, 16, 4.0f, true, true);
    rope.attach(8, crate);

    for (int i = 0; i < 120; ++i) {
        world.step(1.0f / 60.0f);
        rope.step(1.0f / 60.0f, &world);
    }

    std::cout << "[Rope Bridge] midpoint_y=" << rope.particles[8].position.y
              << " attached_crate_y=" << crate.transform.position.y << "\n";
    return 0;
}
