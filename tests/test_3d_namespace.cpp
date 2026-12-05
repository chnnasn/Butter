#include <butter/physics3d/butter3d.h>
#include <cassert>

#ifdef BUTTER_PHYSICS2D_INCLUDED
#error "butter3d.h must stay decoupled from physics2d headers"
#endif

int main() {
    butter::physics3d::World world;
    auto& body = world.create_body().dynamic().at(0, 1, 0).sphere(0.5f).build();
    assert(body.is_dynamic());

    // Verify legacy compatibility types remain exported by standalone butter3d.h.
    butter::physics3d::Material mat{};
    butter::physics3d::SphereCollider sc(0.5f);
    butter::physics3d::BoxCollider bc(0.5f, 0.5f, 0.5f);
    butter::physics3d::CapsuleCollider cc(0.3f, 1.0f);
    butter::physics3d::ContactInfo ci{};
    (void)mat; (void)sc; (void)bc; (void)cc; (void)ci;
    static_assert(sizeof(butter::physics3d::CollisionEvent) > 0);
    static_assert(sizeof(butter::physics3d::TriggerEvent) > 0);
    return 0;
}
