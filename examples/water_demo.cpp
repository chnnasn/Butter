#include "butter/butter.h"
#include "butter/extensions/buoyancy/buoyancy.h"
#include <iostream>

int main() {
    using namespace butter;
    using namespace butter::extensions;

    physics3d::World world;
    auto water = BuoyancyVolume3D::create()
                     .at(0.0f, -2.5f, 0.0f)
                     .box(20.0f, 2.5f, 20.0f)
                     .density(1000.0f)
                     .linear_drag(1.5f)
                     .angular_drag(0.8f)
                     .flow({1.2f, 0.0f, 0.0f})
                     .build();

    auto &crate = world.create_body().dynamic().at(0.0f, -1.5f, 0.0f).box(0.5f, 0.5f, 0.5f).mass(300.0f).build();
    crate.material.density = 0.3f;

    for (int i = 0; i < 180; ++i) {
        water.apply(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }

    std::cout << "[Water Demo] floating crate pos=(" << crate.transform.position.x << ", "
              << crate.transform.position.y << ", " << crate.transform.position.z << ")\n";
    return 0;
}
