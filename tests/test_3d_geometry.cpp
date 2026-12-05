#include <butter/physics3d/butter3d.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

static Shape cube_hull() {
    std::vector<Vec3> vertices;
    for (float x : {-0.5f, 0.5f})
        for (float y : {-0.5f, 0.5f})
            for (float z : {-0.5f, 0.5f})
                vertices.push_back({x, y, z});
    vertices.push_back({0, 0, 0});
    return Convex{std::move(vertices)};
}

static void test_face_clipping() {
    const Shape hull = cube_hull();
    assert(std::get<Convex>(hull).faces.size() == 6);
    std::array<std::uint32_t, 4> ids{};
    for (int step = 0; step < 2; ++step) {
        const Transform pose{{0.12f + step * 1e-4f, 0.97f, -0.07f}, Quat::from_axis_angle(Vec3::up(), 0.2f)};
        auto m = collide(hull, Transform::identity(), hull, pose);
        assert(m.count == 4 && m.normal.y > 0.999f);
        std::array<std::uint32_t, 4> current{};
        for (int i = 0; i < m.count; ++i) {
            assert(std::abs(m.points[i].penetration - 0.03f) < 0.001f);
            current[i] = m.points[i].feature_id;
        }
        std::sort(current.begin(), current.end());
        assert(std::adjacent_find(current.begin(), current.end()) == current.end());
        if (step == 1)
            assert(current == ids);
        ids = current;
    }
    assert(collide(hull, {}, hull, {{0, 1.02f, 0}, {}}).count == 0);
}

static void test_capsule_support() {
    const Shape long_capsule = Capsule{0.25f, 2};
    const Transform lying{{0, 0.44f, 0}, Quat::from_axis_angle({0, 0, 1}, kPi * 0.5f)};
    const auto box = collide(long_capsule, lying, Shape{Box{{0.5f, 0.2f, 1}}}, {});
    assert(box.count == 2 && box.normal.y < -0.99f);
    assert(std::abs(box.points[0].position.x - box.points[1].position.x) > 0.99f);
    const auto pair = collide(long_capsule, lying, Shape{Capsule{0.2f, 0.6f}}, {{0, 0, 0}, lying.rotation});
    assert(pair.count == 2 && pair.normal.y < -0.99f);
    assert(std::abs(pair.points[0].position.x - pair.points[1].position.x) > 1.19f);
}

static void test_terrain() {
    std::vector<float> heights{1, 0, 1, 1, 0, 1, 1, 0, 1};
    const Shape valley = Heightfield{3, 3, 1, heights};
    const auto &mesh = std::get<Heightfield>(valley).terrain();
    assert(mesh.bvh.empty() && mesh.triangles.size() == 8);
    int seen = 0;
    mesh.query_local_aabb({{0.6f, -2, 0.2f}, {0.7f, 2, 0.3f}}, [&](int) { ++seen; });
    assert(seen == 2);
    // Cell 0's east edge, and its internal diagonal.
    assert(!mesh.active_edges[1][1] && !mesh.active_edges[1][0]);
    heights = {0, 1, 0, 0, 1, 0, 0, 1, 0};
    const Heightfield ridge{3, 3, 1, heights};
    assert(ridge.terrain().active_edges[1][1]);
    World world;
    Body &floor = world.create_body().static_body().at(3, 1, -1).heightfield(3, 3, 1, heights).build();
    auto ray = world.raycast({3.75f, 4, -0.5f}, {0, -1, 0}, 10);
    assert(ray && ray->body_index == floor.slot && std::abs(ray->point.y - 1.75f) < 1e-4f);
    auto sweep = world.shape_cast(Shape{Sphere{0.2f}}, {{3.75f, 4, -0.5f}, {}}, {0, -4, 0});
    assert(sweep && sweep->body_index == floor.slot && sweep->fraction > 0.4f && sweep->fraction < 0.55f);
    const Shape flat = Heightfield{2, 2, 2, {0, 0, 0, 0}};
    const Shape box = Box{{0.4f, 0.4f, 0.4f}};
    const auto contact = collide(box, {{1, 0.39f, 1}, {}}, flat, {});
    assert(contact.count == 4 && contact.normal.y < -0.99f);
    const Shape ball = Sphere{0.1f};
    const auto hit =
        sweep_shapes({&ball, {{0.5f, 1, 0.5f}, {}}, {{0.5f, -1, 0.5f}, {}}, 0}, {&flat, {}, {}, 0});
    assert(hit.hit && std::abs(hit.fraction - 0.45f) < 0.01f);
}

static void test_resting_shapes(const World::Config &cfg) {
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(8, 0.5f, 8).build();
    const Shape hull = cube_hull();
    std::vector<Body *> stack;
    for (int i = 0; i < 5; ++i)
        stack.push_back(
            &world.create_body().at(0, 0.5f + i, 0).convex(std::get<Convex>(hull).vertices).build());
    auto &capsule = world.create_body()
                        .at(4, 0.25f, 0)
                        .rotated(Quat::from_axis_angle({0, 0, 1}, kPi / 2))
                        .capsule(0.25f, 1.0f)
                        .build();
    for (int i = 0; i < 600; ++i)
        world.step(1.0f / 60);
    for (int i = 0; i < 5; ++i) {
        assert((stack[i]->transform.position - Vec3{0, 0.5f + i, 0}).length() < 0.12f);
        assert(stack[i]->sleeping);
    }
    assert(std::abs(capsule.transform.position.y - 0.25f) < 0.02f);
    assert(capsule.sleeping);
}

static void test_long_wall_witness() {
    const Shape ball = Sphere{0.2f}, wall = Box{{0.05f, 2, 100}};
    const ShapeSweep projectile{&ball, {{0, 0, 20}, {}}, {{4, 0, 20}, {}}, 0.2f};
    const ShapeSweep target{&wall, {{2, 0, 0}, {}}, {{2, 0, 0}, {}}, 100};
    const auto ab = sweep_shapes(projectile, target), ba = sweep_shapes(target, projectile);
    assert(ab.hit && ba.hit && std::abs(ab.fraction - 0.4375f) < 0.001f);
    assert(ab.fraction == ba.fraction && ab.normal.x > 0.99f && ba.normal.x < -0.99f);
    assert(std::abs(ab.point.z - 20) < 1e-4f);
}
static void test_offset_rotational_sweep() {
    const Shape ball = Sphere{0.15f};
    const Transform start{{}, Quat::from_axis_angle({0, 0, 1}, -kPi / 3)};
    const Transform end{{}, Quat::from_axis_angle({0, 0, 1}, kPi / 3)};
    const ShapeSweep arc{&ball, start, end, 2.15f, {{2, 0, 0}, {}}};
    const ShapeSweep target{&ball, {{2, 0, 0}, {}}, {{2, 0, 0}, {}}, 0};
    const auto hit = sweep_shapes(arc, target);
    // Only the curved body-local trajectory reaches the target.
    assert(hit.hit && !hit.nonconvergent && hit.fraction > 0.41f && hit.fraction < 0.44f);
}
int main() {
    test_offset_rotational_sweep();
    test_long_wall_witness();
    test_resting_shapes(World::Config::game_default());
    test_resting_shapes(World::Config::high_stability());
    test_face_clipping();
    test_capsule_support();
    test_terrain();
}
