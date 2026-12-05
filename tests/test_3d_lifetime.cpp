#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

static void test_lifecycle_handles_and_locking() {
    World world;
    Body &a = world.create_body().dynamic().at(0, 2, 0).sphere(0.5f).build();
    Body &b = world.create_body().dynamic().at(3, 2, 0).box(0.5f, 0.5f, 0.5f).build();
    const auto id_a = world.id(a);
    const auto id_b = world.id(b);
    assert(world.alive(id_a) && world.body(id_a) == &a);
    assert(world.alive(id_b) && world.body(id_b) == &b);

    world.destroy_body(a);
    assert(!world.alive(id_a) && world.body(id_a) == nullptr);
    assert(world.alive(id_b) && world.body(id_b) == &b);

    // Slot reuse increments generation so stale id_a stays invalid.
    Body &c = world.create_body().dynamic().at(6, 2, 0).capsule(0.3f, 0.5f).build();
    const auto id_c = world.id(c);
    assert(!world.alive(id_a));
    assert(world.alive(id_c) && world.body(id_c) == &c);

    // Locked check inside query_batch.
    bool threw = false;
    world.query_batch([&](const World::QueryBatch &) {
        assert(world.locked());
        try {
            world.create_empty_body();
        } catch (const std::logic_error &) {
            threw = true;
        }
    });
    assert(threw && !world.locked());
}

static void test_lifetime_regressions() {
    // set_shape refreshes broadphase proxies immediately for queries.
    {
        World w;
        Body &s = w.create_body().static_body().at(0, 0, 0).sphere(1.0f).build();
        assert(w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}}).empty());
        s.set_shape(Sphere{5.0f});
        const auto hits = w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}});
        assert(hits.size() == 1 && hits[0] == &s);
    }
}

static void test_query_batch_equivalence() {
    World w;
    auto &first = w.create_body().static_body().at(2, 0, 0).sphere(0.5f).build();
    const auto old = w.id(first);
    w.destroy_body(first);
    auto &replacement = w.create_body().static_body().at(3, 0, 0).sphere(0.5f).build();
    const auto current = w.id(replacement);
    assert(current.index == old.index && !w.alive(old) && w.body(current) == &replacement);
    const AABB area{{1, -1, -1}, {5, 1, 1}};
    const auto nearby = w.query_aabb(area);
    const auto direct = w.raycast({}, {1, 0, 0}, 10);
    const auto shape = Shape{Sphere{0.2f}};
    const auto sweep = w.shape_cast(shape, {}, {5,0,0});
    const auto closest = w.closest_point({}, 5);
    const auto overlaps = w.overlap_shape(shape, replacement.transform);
    w.query_batch([&](const World::QueryBatch &batch) {
        assert(batch.query_aabb(area) == nearby && nearby.size() == 1);
        const auto ray = batch.raycast({}, {1, 0, 0}, 10);
        const auto cast = batch.shape_cast(shape, {}, {5,0,0});
        const auto point = batch.closest_point({}, 5);
        assert(ray && direct && ray->distance == direct->distance && ray->body_index == replacement.slot);
        assert(cast && sweep && cast->fraction == sweep->fraction && cast->body_index == replacement.slot);
        assert(point && closest && point->distance == closest->distance && point->body_index == replacement.slot);
        assert(batch.overlap_shape(shape, replacement.transform) == overlaps && overlaps.size() == 1);
    });
}

int main() {
    test_query_batch_equivalence();
    test_lifecycle_handles_and_locking();
    test_lifetime_regressions();
}
