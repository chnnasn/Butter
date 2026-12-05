#include <butter/physics3d/butter3d.h>
#include <cassert>

#ifdef BUTTER_PHYSICS2D_INCLUDED
#error "butter3d.h must stay decoupled from physics2d headers"
#endif

int main() {
    butter::physics3d::World world;
    auto& body = world.create_body().dynamic().at(0, 1, 0).sphere(0.5f).build();
    assert(body.is_dynamic());

    assert(std::get<butter::physics3d::Sphere>(body.shape).radius == 0.5f);
}
