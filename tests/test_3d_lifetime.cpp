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

static void test_clipped_rays() {
    for (int axis = 0; axis < 3; ++axis) {
        for (float sign : {-1.0f, 1.0f}) {
            Vec3 direction{};
            direction[axis] = sign;
            World world(World::Config::game_default());
            // Insert the far shape first. Its rotation cannot affect its spherical surface.
            const Body &far = world.create_body().static_body().sphere(1)
                .rotated(0.2f, 0.3f, 0.7f).at(direction * 8).build();
            Body &near = world.create_body().static_body().box(1, 1, 1).at(direction * 4).build();
            auto skip_near = [&](const Body &b, const Fixture *) { return &b != &near; };
            auto check = [&](const std::optional<RaycastHit> &hit, const Body &body, float distance) {
                assert(hit && hit->body_index == body.slot && std::abs(hit->distance-distance) < 1e-5f);
                assert((hit->normal + direction).length() < 1e-5f);
            };
            world.query_batch([&](const World::QueryBatch &batch) {
                check(batch.raycast({}, direction * 2, 3), near, 3);
                check(batch.raycast({}, direction, 8, skip_near), far, 7);
                assert(!batch.raycast({}, direction, 2.99f));
                // Rays originating inside the box can still hit the sphere farther along.
                check(batch.raycast(near.transform.position, direction, 8), far, 3);
                const auto boundary = batch.raycast(direction * 3, direction, 1);
                assert(boundary && boundary->body_index == near.slot && boundary->distance == 0);
            });
            // Batch synchronization must see a direct edit even in the game preset.
            near.transform.position = direction * -4;
            world.query_batch([&](const World::QueryBatch &batch) {
                check(batch.raycast({}, direction, 8), far, 7);
                Vec3 slanted = direction;
                slanted[(axis + 1) % 3] = 0.04f;
                const auto oblique = batch.raycast({}, slanted, 8);
                assert(oblique && oblique->body_index == far.slot);
                assert(std::abs((oblique->point - far.transform.position).length() - 1) < 1e-5f);
            });
        }
    }
}

static void test_tree_rays_against_full_scan() {
    World tree;
    World::Config config;
    config.enable_broadphase = false;
    World scan(config);
    for (World *w : {&tree, &scan}) {
        for (int i = 0; i < 12; ++i) {
            w->create_body().static_body().at(i % 4 - 1.5f, 0.2f * (i % 3), i / 4 - 1.0f)
                .rotated(0.05f * i, 0.13f * i, 0.08f).box(0.36f, 0.48f, 0.33f).build();
        }
    }
    tree.query_batch([&](const World::QueryBatch &t) {
        for (int i = -6; i <= 6; ++i) {
            for (int j = -5; j <= 5; ++j) {
                const Vec3 origin{i * 0.4f, 4.0f, j * 0.4f};
                for (Vec3 dir : {Vec3{0,-1,0}, Vec3{0.1f,-1,0.06f}, Vec3{-0.3f,-1,0.2f}}) {
                    const auto expected = scan.raycast(origin, dir, 6.0f);
                    const auto actual = t.raycast(origin, dir, 6.0f);
                    assert(bool(actual) == bool(expected));
                    if (!actual) continue;
                    assert(actual->body_index == expected->body_index);
                    assert(std::abs(actual->distance - expected->distance) < 1e-5f);
                    assert((actual->normal - expected->normal).length() < 1e-5f);
                }
            }
        }
    });
}

int main() {
    test_tree_rays_against_full_scan();
    test_clipped_rays();
    test_query_batch_equivalence();
    test_lifecycle_handles_and_locking();
    test_lifetime_regressions();
}
