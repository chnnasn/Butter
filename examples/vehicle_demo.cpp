#include "butter/butter.h"
#include "butter/extensions/vehicle/vehicle.h"
#include <iostream>

int main() {
    using namespace butter;
    using namespace butter::extensions;

    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(200, 0.5f, 200).build();
    auto &chassis = world.create_body().dynamic().at(0, 0.7f, 0).box(0.9f, 0.35f, 2.0f).mass(1200.0f).build();
    auto car = RaycastVehicle3D::create_four_wheel(chassis);
    car.set_controls(0.85f, 0.0f, 0.15f, false);

    for (int i = 0; i < 180; ++i) {
        car.step(world, 1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }

    std::cout << "[Vehicle Demo] speed=" << car.forward_speed() << " m/s gear=" << car.current_gear
              << " rpm=" << car.engine_rpm << " pos=(" << chassis.transform.position.x << ", "
              << chassis.transform.position.y << ", " << chassis.transform.position.z << ")\n";
    return 0;
}
