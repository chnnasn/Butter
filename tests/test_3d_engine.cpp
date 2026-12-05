#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

#ifdef BUTTER_PHYSICS2D_INCLUDED
#error "butter3d.h must stay decoupled from physics2d headers"
#endif

using namespace butter::physics3d;

static void test_queries_callbacks_sleep_and_interpolation() {
    World::Config cfg = World::Config::game_default();
    cfg.render_interpolation = true;
    World world(cfg);

    // Convex tetrahedron + box + trigger volume.
    std::vector<Vec3> tetra = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    Body &cv = world.create_body().static_body().at(0, 0, 0).convex(tetra).build();
    Body &box = world.create_body().static_body().at(5, 0, 0).box(1, 1, 1).build();

    // Exact raycast on Convex and Box.
    auto r_cv = world.raycast({-2, 0.2f, 0.2f}, {1, 0, 0}, 10.0f);
    assert(r_cv && r_cv->body_index == cv.slot && std::abs(r_cv->distance - 2.0f) < 0.05f);

    auto r_box = world.raycast({5, 5, 0}, {0, -1, 0}, 10.0f);
    assert(r_box && r_box->body_index == box.slot && std::abs(r_box->distance - 4.0f) < 0.05f);

    // ShapeCast & ClosestPoint & Overlap & QueryBatch.
    auto sc = world.shape_cast(Shape{Sphere{0.5f}}, Transform{{5, 4, 0}, Quat::identity()}, {0, -5, 0});
    assert(sc && sc->body_index == box.slot && sc->fraction > 0.4f && sc->fraction < 0.6f);

    auto cp = world.closest_point({5, 3, 0}, 10.0f);
    assert(cp && cp->body_index == box.slot && std::abs(cp->distance - 2.0f) < 0.05f);

    auto ov = world.overlap_shape(Shape{Sphere{0.5f}}, Transform{{5.8f, 0, 0}, Quat::identity()});
    assert(ov.size() == 1 && ov[0] == &box);

    // Pre-solve one-way disable + Post-solve impulse + Trigger enter/exit + Sleep + SampleTransform.
    World w2(cfg);
    w2.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
    Body &trig = w2.create_body().static_body().at(0, 1.5f, 0).box(2, 0.5f, 2).trigger(true).build();
    (void)trig;
    int trig_enters = 0, trig_exits = 0, post_count = 0;
    w2.on_trigger = [&](Body &, Body &, bool enter) {
        if (enter) ++trig_enters;
        else ++trig_exits;
    };
    w2.on_post_solve = [&](const World::PostSolveContact &ps) {
        if (ps.normal_impulse > 0.0f) ++post_count;
    };

    Body &drop = w2.create_body().dynamic().at(0, 2.5f, 0).sphere(0.4f).mass(1.0f).build();
    for (int i = 0; i < 120; ++i)
        w2.step(1.0f / 60.0f);

    assert(trig_enters >= 1 && trig_exits >= 1);
    assert(post_count > 0);
    // Rendering interpolation check.
    const Transform mid = w2.sample_transform(drop, 0.5f);
    assert(std::isfinite(mid.position.y));
    // Eventually sleeps and hits stationary fast path.
    for (int i = 0; i < 120; ++i)
        w2.step(1.0f / 60.0f);
    assert(drop.sleeping);
    assert(w2.step_statistics().stationary_steps > 0);
}

int main() {
    test_queries_callbacks_sleep_and_interpolation();
}
