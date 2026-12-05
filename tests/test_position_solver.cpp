#include <butter/butter.h>

#include <algorithm>
#include <cassert>
#include <cmath>

using namespace butter::physics3d;

static void test_box_pile(World::Config config) {
    config.solver_iterations = 6;
    World stack_world(config);
    stack_world.create_body().static_body().at(0, 0, 0).box(10, .5f, 10).build();
    std::vector<Body *> stack;
    for (int layer = 0; layer < 3; ++layer) {
        for (int x = 0; x < 3; ++x) {
            for (int z = 0; z < 3; ++z) {
                stack.push_back(&stack_world.create_body().dynamic()
                    .at((x - 1) * 1.02f, 2.0f + layer * 1.02f, (z - 1) * 1.02f)
                    .mass(2.0f).box(.5f, .5f, .5f).friction(.85f).build());
            }
        }
    }
    float max_speed = 0.0f;
    for (int i = 0; i < 600; ++i) {
        stack_world.step(1.0f / 120.0f);
        for (const Body *body : stack) {
            if (body->velocity.length() > max_speed) {
                max_speed = body->velocity.length();
            }
        }
    }
    assert(max_speed < 8.0f);
    if (config.ccd.enabled && config.solver_mode == SolverMode::Impulse) {
        for (const auto *body : stack) {
            assert(body->transform.position.y > 0.85f);
            assert(body->sleeping);
        }
        assert(!stack_world.ccd_statistics().limited);
    }
}

static void test_position_solver(SolverMode mode) {
    World::Config config;
    config.solver_mode = mode;
    config.fixed_timestep = 1.0f / 120.0f;
    config.position_iterations = 8;
    config.ccd.enabled = false; // Exercise discrete contact and position correction.
    World world(config);

    world.create_body().static_body().at(0, 0, 0).box(10, 0.5f, 10).build();
    auto& box = world.create_body().dynamic().at(0, 5, 0)
                    .mass(1.0f).box(0.5f, 0.5f, 0.5f)
                    .friction(0.8f).restitution(0.0f).build();

    for (int i = 0; i < 360; ++i) {
        world.step(1.0f / 120.0f);
    }

    // Ground top is y=.5 and box half-height is .5. A small tolerance allows
    // for the contact slop used by the position solver.
    assert(std::abs(box.transform.position.y - 1.0f) < 0.08f);
    assert(std::abs(box.velocity.y) < 0.25f);

    test_box_pile(config);

    // Convex support mapping participates in the same position correction path.
    config.solver_iterations = 4;
    World convex_world(config);
    convex_world.create_body().static_body().at(0, 0, 0)
        .box(10, 0.5f, 10).build();
    const std::vector<Vec3> tetra{{-0.45f, -0.45f, -0.45f},
                                  {0.45f, -0.45f, -0.45f},
                                  {-0.45f, 0.45f, -0.45f},
                                  {-0.45f, -0.45f, 0.45f}};
    Convex convex_probe(tetra);
    Box ground_probe{{10.0f, 0.5f, 10.0f}};
    const Transform probe_pose{{0, 0.9f, 0}};
    auto contact = collide(convex_probe, probe_pose, ground_probe, Transform::identity());
    assert(contact.count > 0 && contact.normal.y < 0 && contact.points[0].penetration > 0);
    contact = collide(ground_probe, Transform::identity(), convex_probe, probe_pose);
    assert(contact.count > 0 && contact.normal.y > 0 && contact.points[0].penetration > 0);
    auto& convex = convex_world.create_body().dynamic().at(0, 4, 0)
                       .mass(1.0f).convex(tetra).friction(0.8f).build();
    int convex_collisions = 0;
    convex_world.on_pre_solve = [&](const World::PreSolveContact&) { ++convex_collisions; };
    for (int i = 0; i < 360; ++i) convex_world.step(1.0f / 120.0f);
    assert(convex_collisions > 0);
    assert(convex.transform.position.y > 0.8f && convex.transform.position.y < 2.0f);
    assert(std::abs(convex.velocity.y) < 0.5f);

    config.position_iterations = 6;
    config.solver_iterations = 4;
    World mesh_world(config);
    const std::vector<Vec3> mesh_vertices{{-5, 0, -5}, {5, 0, -5},
                                           {5, 0, 5}, {-5, 0, 5}};
    const std::vector<Mesh::Triangle> mesh_triangles{{0, 1, 2},
                                                              {0, 2, 3}};
    mesh_world.create_body().static_body().mesh(mesh_vertices, mesh_triangles).build();
    auto& mesh_ball = mesh_world.create_body().dynamic().at(0, 3, 0)
                          .sphere(0.5f).friction(0.8f).build();
    auto& mesh_convex = mesh_world.create_body().dynamic().at(2, 3, 0)
                            .convex(tetra).friction(0.8f).build();
    for (int i = 0; i < 300; ++i) mesh_world.step(1.0f / 120.0f);
    assert(mesh_ball.transform.position.y > 0.4f && mesh_ball.transform.position.y < 0.7f);
    assert(std::abs(mesh_ball.velocity.y) < 0.5f);
    assert(mesh_convex.transform.position.y > 0.4f && mesh_convex.transform.position.y < 2.0f);
    assert(std::abs(mesh_convex.velocity.y) < 0.5f);
}

int main() {
    World::Config config;
    config.position_iterations = 8;
    test_box_pile(config); // Default CCD must transfer a resting pile to discrete support.
    test_position_solver(SolverMode::Impulse);
    test_position_solver(SolverMode::PBD);
}
