#include "butter/butter.h"
#include "butter/extensions/ragdoll/ragdoll.h"
#include <iostream>

int main() {
    using namespace butter;
    using namespace butter::extensions;

    physics3d::World world;
    world.create_body().static_body().at(0, -0.5f, 0).box(30, 0.5f, 30).build();
    auto ragdoll = Ragdoll3D::create_humanoid(world, {0.0f, 2.0f, 0.0f}, 1.0f);
    ragdoll.apply_hit_impulse(2, {12.0f, 2.0f, 0.0f}, ragdoll.bones[2].body->transform.position);

    for (int i = 0; i < 120; ++i) {
        ragdoll.enforce_limits(1.0f / 60.0f);
        world.step(1.0f / 60.0f);
    }

    std::cout << "[Ragdoll Demo] bones=" << ragdoll.bones.size()
              << " pelvis_y=" << ragdoll.bones[0].body->transform.position.y
              << " head_x=" << ragdoll.bones[2].body->transform.position.x << "\n";
    return 0;
}
