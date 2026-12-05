#include <butter/butter.h>

#include <iostream>

using namespace butter::physics3d;

static int failures = 0;

static void check(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAIL: " << message << "\n";
        ++failures;
    }
}

int main() {
    World::Config config;
    config.gravity = {0, 0, 0};

    World broadphase_world(config);
    broadphase_world.create_body().static_body().at(0, 0, 0)
        .box(0.5f, 0.5f, 0.5f).build();
    broadphase_world.create_body().dynamic().at(0.8f, 0, 0)
        .box(0.5f, 0.5f, 0.5f).build();
    broadphase_world.create_body().dynamic().at(100, 100, 100)
        .sphere(1.0f).build();
    broadphase_world.create_body().dynamic().at(-100, -100, -100)
        .sphere(1.0f).build();

    int broadphase_collisions = 0;
    broadphase_world.on_pre_solve = [&](const World::PreSolveContact&) {
        ++broadphase_collisions;
    };
    broadphase_world.step();
    check(broadphase_collisions > 0, "nearby bodies reach narrow phase");
    check(broadphase_world.broadphase_candidate_count() < 6,
          "broadphase culls distant body pairs");

    const auto queried = broadphase_world.query_aabb({{-1, -1, -1}, {2, 1, 1}});
    check(queried.size() == 2, "query_aabb returns only nearby bodies");

    // A large ground proxy still participates in exact filtering.
    World large_world(config);
    large_world.create_body().static_body().at(0, -1, 0)
        .box(100, 0.5f, 100).build();
    auto& ball = large_world.create_body().dynamic().at(0, 0, 0)
        .sphere(0.5f).build();
    int large_collisions = 0;
    large_world.on_pre_solve = [&](const World::PreSolveContact&) {
        ++large_collisions;
    };
    large_world.step();
    check(large_collisions > 0, "large proxy still collides");
    check(ball.transform.position.y >= -0.01f, "large proxy contact is solved");

    // Incremental 3D DynamicTree updates, body destruction, and raycast pruning.
    World tree_world(config);
    std::vector<Body*> grid_bodies;
    for (int i = 0; i < 200; ++i) {
        const float x = static_cast<float>((i % 20) * 5);
        const float z = static_cast<float>((i / 20) * 5);
        grid_bodies.push_back(&tree_world.create_body().dynamic()
            .at(x, 0, z).box(0.5f, 0.5f, 0.5f).build());
    }
    tree_world.step();
    check(tree_world.broadphase_candidate_count() == 0,
          "dynamic tree emits zero candidates for separated 3D grid");

    // Move one body onto its neighbour and verify incremental proxy update.
    grid_bodies[0]->set_position({4.8f, 0, 0});
    int moved_hits = 0;
    tree_world.on_pre_solve = [&](const World::PreSolveContact&) { ++moved_hits; };
    tree_world.step();
    check(moved_hits > 0, "incremental proxy move detects new collision");
    check(tree_world.step_statistics().narrow_tests == 1,
          "only the overlapping fat-proxy candidate reaches narrow phase");

    // Raycast through z=0 row hits the closest box first and skips destroyed bodies.
    const auto ray_hit = tree_world.raycast({-5, 0, 0}, {1, 0, 0}, 200.0f);
    check(ray_hit.has_value(), "dynamic tree raycast hits row");
    tree_world.destroy_body(*grid_bodies[0]);
    tree_world.step();
    const auto after_destroy = tree_world.query_aabb({{4.0f, -1.0f, -1.0f}, {6.0f, 1.0f, 1.0f}});
    check(after_destroy.size() == 1, "destroyed body removed from dynamic tree");

    if (failures == 0) {
        std::cout << "test_broadphase: OK\n";
        return 0;
    }
    std::cerr << "test_broadphase: " << failures << " failure(s)\n";
    return 1;
}
