#include <butter/physics3d/butter3d.h>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>

using namespace butter::physics3d;

static void run_scene(const std::string &label, World::Config cfg, int stacks, int height, int steps) {
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(200, 0.5f, 200).friction(0.6f).build();
    for (int s = 0; s < stacks; ++s) {
        const float x = float(s % 8) * 3.0f;
        const float z = float(s / 8) * 3.0f;
        for (int h = 0; h < height; ++h) {
            world.create_body()
                .dynamic()
                .at(x, 0.5f + float(h) * 1.0f, z)
                .box(0.5f, 0.5f, 0.5f)
                .friction(0.6f)
                .build();
        }
    }

    const auto t0 = std::chrono::steady_clock::now();
    std::size_t total_contacts = 0;
    std::size_t total_packets = 0;
    std::size_t stationary = 0;
    for (int i = 0; i < steps; ++i) {
        world.step(1.0f / 60.0f);
        total_contacts += world.step_statistics().active_constraints;
        total_packets += world.step_statistics().simd_packets;
        stationary += world.step_statistics().stationary_steps;
    }
    const double ms = std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
    std::cout << std::left << std::setw(22) << label
              << " | bodies=" << std::setw(4) << world.body_count()
              << " | total=" << std::fixed << std::setprecision(2) << std::setw(7) << ms << " ms"
              << " | avg=" << std::setprecision(3) << (ms / double(steps)) << " ms/step"
              << " | contacts=" << (total_contacts / std::size_t(steps))
              << " | simd_pkts=" << total_packets
              << " | stationary=" << stationary << "\n";
}

int main() {
    std::cout << "=== Butter 3D Physics Benchmark (16 stacks x 5 boxes = 80 dynamic bodies, 120 steps) ===\n";
    run_scene("game_default", World::Config::game_default(), 16, 5, 120);
    run_scene("high_stability", World::Config::high_stability(), 16, 5, 120);
    run_scene("high_throughput_simd", World::Config::high_throughput(), 16, 5, 120);
    return 0;
}
