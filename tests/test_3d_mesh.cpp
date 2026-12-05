#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

static void test_shapes_mesh_and_inertia() {
    // Compound fixture mass & parallel-axis theorem.
    World world;
    Body &compound = world.create_empty_body();
    compound.type = BodyType::Dynamic;
    Fixture f1{};
    f1.shape = Box{{0.5f, 0.5f, 0.5f}};
    f1.local = Transform{{-1.0f, 0.0f, 0.0f}, Quat::identity()};
    f1.material.density = 2.0f;
    Fixture f2{};
    f2.shape = Box{{0.5f, 0.5f, 0.5f}};
    f2.local = Transform{{1.0f, 0.0f, 0.0f}, Quat::identity()};
    f2.material.density = 2.0f;
    world.add_fixture(compound, f1);
    world.add_fixture(compound, f2);
    assert(std::abs(compound.mass - 4.0f) < 1e-4f);
    assert(compound.local_center.length() < 1e-4f);
    // Parallel axis theorem increases Iy and Iz relative to single centered boxes.
    assert(compound.inertia.m[1][1] > compound.inertia.m[0][0]);

    // BVH Mesh flat floor (2 triangles sharing diagonal edge) + rolling sphere (no ghost bounce).
    World mesh_world;
    std::vector<Vec3> verts = {{-10, 0, -10}, {10, 0, -10}, {10, 0, 10}, {-10, 0, 10}};
    std::vector<Mesh::Triangle> tris = {{0, 2, 1}, {0, 3, 2}};
    mesh_world.create_body().static_body().at(0, 0, 0).mesh(verts, tris).friction(0.0f).build();
    Body &ball = mesh_world.create_body()
                     .dynamic()
                     .at(-2.0f, 0.5f, -2.0f)
                     .sphere(0.5f)
                     .velocity(4.0f, 0.0f, 4.0f)
                     .friction(0.0f)
                     .restitution(0.0f)
                     .build();
    for (int i = 0; i < 60; ++i)
        mesh_world.step(1.0f / 60.0f);
    // Ball crosses the internal diagonal cleanly without jumping up.
    assert(ball.transform.position.x > 0.5f);
    assert(std::abs(ball.transform.position.y - 0.5f) < 0.08f);
}

static void test_mesh_regressions() {
    // Mesh vertex edit + build_acceleration() invalidates broadphase proxy.
    {
        World w;
        std::vector<Vec3> verts = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
        std::vector<Mesh::Triangle> tris = {{0, 1, 2}};
        Body &m = w.create_body().static_body().at(0, 0, 0).mesh(verts, tris).build();
        assert(w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}}).empty());
        auto &mesh = std::get<Mesh>(m.shape);
        mesh.vertices[1].x = 5.0f;
        mesh.build_acceleration();
        const auto hits = w.query_aabb({{3.5f, -0.5f, -0.5f}, {4.5f, 0.5f, 0.5f}});
        assert(hits.size() == 1 && hits[0] == &m);
    }
}

static Mesh strip(int columns, int rows) {
    std::vector<Vec3> vertices;
    std::vector<Mesh::Triangle> faces;
    for (int z = 0; z <= rows; ++z)
        for (int x = 0; x <= columns; ++x)
            vertices.push_back({float(x), std::max(0, 6 - x) * 0.06f, float(z)});
    for (int z = 0; z < rows; ++z) {
        for (int x = 0; x < columns; ++x) {
            const auto a = static_cast<std::uint32_t>(z * (columns + 1) + x);
            const auto c = a + columns + 1;
            faces.push_back({a, c, a + 1});
            faces.push_back({a + 1, c, c + 1});
        }
    }
    return Mesh{std::move(vertices), std::move(faces)};
}

static void test_terrain_traversal() {
    auto count = [](const Mesh &mesh) {
        int visits = 0;
        mesh.query_local_aabb({{2.2f, -0.1f, 1.2f}, {2.8f, 1, 1.8f}}, [&](int) { ++visits; });
        return visits;
    };
    const int small = count(strip(10, 4)), large = count(strip(40, 40));
    assert(small >= 2 && large >= 2 && large <= small + 8);
    const Mesh terrain = strip(32, 4);
    for (bool box : {false, true}) {
        World w(World::Config::game_default());
        w.create_body().static_body().mesh(terrain.vertices, terrain.triangles).friction(0).build();
        auto builder = w.create_body();
        if (box) builder.box(0.25f, 0.25f, 0.25f);
        else builder.sphere(0.25f);
        Body &slider = builder.at(1, 0.555f, 2.3f).velocity(6, -0.36f, 0).friction(0).damping(0, 0).build();
        for (int step = 0; step < 120; ++step) {
            w.step();
            const Vec3 p = slider.transform.position;
            const float surface = std::max(0.0f, 6 - p.x) * 0.06f;
            assert(p.y >= surface + 0.20f && p.y <= surface + 0.34f);
            assert(slider.velocity.y < 0.8f);
        }
        assert(slider.transform.position.x > 10);
    }
}

int main() {
    test_terrain_traversal();
    test_shapes_mesh_and_inertia();
    test_mesh_regressions();
}
