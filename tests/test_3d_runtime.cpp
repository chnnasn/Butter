#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>
#include <thread>

using namespace butter::physics3d;

static void test_parallel_and_simd_throughput() {
    World::Config cfg = World::Config::high_throughput();
    cfg.parallel_for = [](std::size_t count, const std::function<void(std::size_t)> &fn) {
        std::vector<std::thread> threads;
        threads.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            threads.emplace_back([&, i]() { fn(i); });
        for (auto &t : threads) t.join();
    };
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(100, 0.5f, 100).build();

    // 4 separated islands, each a 2-box stack.
    for (int island = 0; island < 4; ++island) {
        const float x = float(island) * 6.0f;
        world.create_body().dynamic().at(x, 0.5f, 0).box(0.5f, 0.5f, 0.5f).build();
        world.create_body().dynamic().at(x, 1.5f, 0).box(0.5f, 0.5f, 0.5f).build();
    }
    for (int i = 0; i < 30; ++i)
        world.step(1.0f / 60.0f);
    assert(world.step_statistics().solver_islands >= 4);
}

static void test_runtime_regressions() {
    // External force applies across ALL substeps of a step(dt) call.
    {
        World::Config cfg;
        cfg.gravity = {0, 0, 0};
        cfg.substeps = 4;
        World w(cfg);
        Body &b = w.create_body().dynamic().at(0, 0, 0).sphere(0.5f).mass(1.0f).damping(0, 0).build();
        b.apply_force({4.0f, 0.0f, 0.0f});
        w.step(1.0f);
        assert(std::abs(b.velocity.x - 4.0f) < 1e-3f);
    }
    // Forces applied inside on_post_solve persist into the next step.
    {
        World::Config cfg;
        cfg.gravity = {0, -9.81f, 0};
        World w(cfg);
        w.create_body().static_body().at(0, -0.5f, 0).box(10, 0.5f, 10).build();
        w.create_body().dynamic().at(0, 0.45f, 0).sphere(0.5f).mass(1.0f).build();
        Body &target = w.create_body().dynamic().at(10, 5, 0).sphere(0.5f).mass(1.0f)
                           .gravity_enabled(false).damping(0, 0).build();
        bool applied = false;
        w.on_post_solve = [&](const World::PostSolveContact &) {
            if (!applied) {
                target.apply_force({4.0f, 0.0f, 0.0f});
                applied = true;
            }
        };
        w.step(1.0f / 60.0f);
        assert(applied);
        w.step(1.0f / 60.0f);
        assert(target.velocity.x > 0.05f);
    }
}

struct BodyState {
    Transform pose;
    Vec3 velocity, spin;
};

static std::vector<BodyState> simulate_islands(bool packets, bool threaded) {
    auto cfg = World::Config::game_default();
    cfg.simd_contacts = cfg.graph_colored_simd = packets;
    std::size_t parallel_calls = 0;
    if (threaded) {
        cfg.parallel_for = [&](std::size_t n, const auto &job) {
            ++parallel_calls;
            std::thread worker([&] { for (std::size_t i = 1; i < n; i += 2) job(i); });
            for (std::size_t i = 0; i < n; i += 2) job(i);
            worker.join();
        };
    }
    World w(cfg);
    w.create_body().static_body().at(0, -0.5f, 0).box(40, 0.5f, 4).build();
    std::vector<Body *> bodies;
    for (int island = 0; island < 4; ++island) {
        for (float y : {0.5f, 1.5f, 2.5f}) {
            bodies.push_back(&w.create_body().at(5.f * island, y, 0).box(0.5f, 0.5f, 0.5f).build());
        }
        bodies.back()->apply_impulse({0.2f, 0, -0.1f});
    }
    std::size_t packets_solved = 0;
    for (int i = 0; i < 12; ++i) {
        w.step();
        packets_solved += w.step_statistics().simd_packets;
    }
    assert((parallel_calls > 0) == threaded && (packets_solved > 0) == packets);
    std::vector<BodyState> result;
    for (const Body *b : bodies) result.push_back({b->transform, b->velocity, b->angular_velocity});
    return result;
}

static void test_world_solver_equivalence() {
    const auto reference = simulate_islands(false, false);
    for (bool packets : {false, true}) {
        for (bool threaded : {false, true}) {
            const auto result = simulate_islands(packets, threaded);
            for (std::size_t i = 0; i < result.size(); ++i) {
                assert((result[i].pose.position - reference[i].pose.position).length() < 0.005f);
                assert(quat_angle_between(result[i].pose.rotation, reference[i].pose.rotation) < 0.01f);
                assert((result[i].velocity - reference[i].velocity).length() < 0.05f);
                assert((result[i].spin - reference[i].spin).length() < 0.05f);
            }
        }
    }
}

int main() {
    test_world_solver_equivalence();
    test_parallel_and_simd_throughput();
    test_runtime_regressions();
}
