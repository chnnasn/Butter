#include "butter/butter.h"
#include "butter/core/jobs.h"
#include "butter/core/profiler.h"
#include "butter/tools/diagnostics.h"
#include "butter/tools/snapshot.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <new>
#include <numeric>
#include <string>
#include <vector>

// Lightweight global allocation counter for steady-state allocation verification.
static std::atomic<uint64_t> g_bench_allocs{0};
static std::atomic<bool> g_count_allocs{false};

void *operator new(std::size_t size) {
    if (g_count_allocs.load(std::memory_order_relaxed))
        g_bench_allocs.fetch_add(1, std::memory_order_relaxed);
    if (void *p = std::malloc(size ? size : 1))
        return p;
    throw std::bad_alloc();
}
void operator delete(void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }

using namespace butter;

namespace {

enum class RunMode { NaturalSleep, ForcedAwake, QualityMatched };

struct ScenarioResult {
    int index{0};
    std::string dim;
    std::string category;
    std::string name;
    double p50_us{0.0};
    double p95_us{0.0};
    double p99_us{0.0};
    double mean_us{0.0};
    uint64_t steady_allocs{0};
    bool finite_ok{true};
};

double percentile(std::vector<double> v, double p) {
    if (v.empty())
        return 0.0;
    std::sort(v.begin(), v.end());
    const std::size_t idx = static_cast<std::size_t>(std::clamp(p, 0.0, 1.0) * static_cast<double>(v.size() - 1));
    return v[idx];
}

template <typename StepFn, typename AuditFn>
ScenarioResult measure_scenario(int index, const char *dim, const char *category, const char *name,
                                int warmup, int steps, StepFn &&step_fn, AuditFn &&audit_fn) {
    for (int i = 0; i < warmup; ++i)
        step_fn(i);

    std::vector<double> samples_us;
    samples_us.reserve(static_cast<std::size_t>(steps));
    g_bench_allocs.store(0, std::memory_order_relaxed);
    g_count_allocs.store(true, std::memory_order_relaxed);

    for (int i = 0; i < steps; ++i) {
        const auto t0 = std::chrono::steady_clock::now();
        step_fn(warmup + i);
        const auto t1 = std::chrono::steady_clock::now();
        samples_us.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count());
    }

    g_count_allocs.store(false, std::memory_order_relaxed);
    const uint64_t allocs = g_bench_allocs.load(std::memory_order_relaxed);

    ScenarioResult r{};
    r.index = index;
    r.dim = dim;
    r.category = category;
    r.name = name;
    r.p50_us = percentile(samples_us, 0.50);
    r.p95_us = percentile(samples_us, 0.95);
    r.p99_us = percentile(samples_us, 0.99);
    r.mean_us = std::accumulate(samples_us.begin(), samples_us.end(), 0.0) /
                static_cast<double>(std::max<std::size_t>(1, samples_us.size()));
    r.steady_allocs = allocs;
    r.finite_ok = audit_fn();
    return r;
}

void configure_2d(physics2d::World &w, RunMode mode) {
    if (mode == RunMode::QualityMatched) {
        w.mutable_config().solver_iterations = 8;
        w.mutable_config().position_iterations = 4;
    }
}

void configure_3d(physics3d::World &w, RunMode mode) {
    if (mode == RunMode::QualityMatched) {
        w.mutable_config().solver_iterations = 8;
        w.mutable_config().position_iterations = 4;
    }
}

struct MeshData3D {
    std::vector<math::Vec3> vertices;
    std::vector<physics3d::Mesh::Triangle> triangles;
};

MeshData3D make_grid_mesh_3d(int nx, int nz, float cell) {
    MeshData3D out;
    out.vertices.reserve(static_cast<std::size_t>((nx + 1) * (nz + 1)));
    for (int z = 0; z <= nz; ++z) {
        for (int x = 0; x <= nx; ++x) {
            const float wx = (x - nx / 2) * cell;
            const float wz = (z - nz / 2) * cell;
            const float wy = 0.25f * std::sin(wx * 0.5f) * std::cos(wz * 0.5f);
            out.vertices.push_back({wx, wy, wz});
        }
    }
    const std::uint32_t stride = static_cast<std::uint32_t>(nx + 1);
    for (int z = 0; z < nz; ++z) {
        for (int x = 0; x < nx; ++x) {
            const std::uint32_t i00 = static_cast<std::uint32_t>(z) * stride + static_cast<std::uint32_t>(x);
            const std::uint32_t i10 = i00 + 1;
            const std::uint32_t i01 = i00 + stride;
            const std::uint32_t i11 = i01 + 1;
            out.triangles.push_back({i00, i10, i11});
            out.triangles.push_back({i00, i11, i01});
        }
    }
    return out;
}

std::vector<float> make_heightfield_3d(int nx, int nz) {
    std::vector<float> heights(static_cast<std::size_t>(nx * nz));
    for (int z = 0; z < nz; ++z)
        for (int x = 0; x < nx; ++x)
            heights[static_cast<std::size_t>(z * nx + x)] = 0.4f * std::sin(x * 0.35f) * std::cos(z * 0.35f);
    return heights;
}

} // namespace

int main(int argc, char **argv) {
    bool quick = false;
    RunMode mode = RunMode::NaturalSleep;
    std::string filter;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--quick") quick = true;
        else if (a == "--mode" && i + 1 < argc) {
            const std::string m = argv[++i];
            if (m == "awake") mode = RunMode::ForcedAwake;
            else if (m == "quality") mode = RunMode::QualityMatched;
            else mode = RunMode::NaturalSleep;
        } else if (a == "--filter" && i + 1 < argc) {
            filter = argv[++i];
        }
    }

    const int warmup = quick ? 2 : 10;
    const int steps = quick ? 6 : 30;
    const float dt = 1.0f / 60.0f;
    std::vector<ScenarioResult> results;
    int idx = 0;

    auto should_run = [&](const char *dim, const char *cat, const char *name) {
        ++idx;
        if (filter.empty())
            return true;
        const std::string full = std::string(dim) + "/" + cat + "/" + name;
        return full.find(filter) != std::string::npos;
    };

    auto run_2d = [&](const char *cat, const char *name, auto &&setup_fn, auto &&custom_step, int custom_steps = -1) {
        if (!should_run("2D", cat, name))
            return;
        physics2d::World w;
        configure_2d(w, mode);
        setup_fn(w);
        results.push_back(measure_scenario(
            idx, "2D", cat, name, warmup, custom_steps > 0 ? custom_steps : steps,
            [&](int s) { custom_step(w, s); },
            [&]() { return tools::audit_world(w).healthy(); }));
    };

    auto run_3d = [&](const char *cat, const char *name, auto &&setup_fn, auto &&custom_step, int custom_steps = -1) {
        if (!should_run("3D", cat, name))
            return;
        physics3d::World w;
        configure_3d(w, mode);
        setup_fn(w);
        results.push_back(measure_scenario(
            idx, "3D", cat, name, warmup, custom_steps > 0 ? custom_steps : steps,
            [&](int s) { custom_step(w, s); },
            [&]() { return tools::audit_world(w).healthy(); }));
    };

    auto step2d = [&](physics2d::World &w, int) {
        if (mode != RunMode::NaturalSleep)
            w.for_each_body([](physics2d::Body &b) { if (b.type == physics2d::BodyType::Dynamic) b.wake(); });
        w.step(dt);
    };
    auto step3d = [&](physics3d::World &w, int) {
        if (mode != RunMode::NaturalSleep)
            w.for_each_body([](physics3d::Body &b) { if (b.type == physics3d::BodyType::Dynamic) b.wake(); });
        w.step(dt);
    };

    // ===================== 2D SCENARIOS (1..40) =====================
    // 1. Basic Rigid (5)
    run_2d("basic", "free_motion_500", [&](auto &w) {
        w.mutable_config().gravity = {0, 0};
        for (int i = 0; i < 500; ++i)
            w.create_body().dynamic().at((i % 25) * 3.0f, (i / 25) * 3.0f).circle(0.35f).velocity(1.5f, 0.5f).build();
    }, step2d);
    run_2d("basic", "box_stack_15", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        for (int i = 0; i < 15; ++i)
            w.create_body().dynamic().at(0, 0.5f + i * 1.01f).box(0.5f, 0.5f).build();
    }, step2d);
    run_2d("basic", "sleeping_stacks_5x10", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(40, 0.5f).build();
        for (int c = 0; c < 5; ++c)
            for (int r = 0; r < 10; ++r)
                w.create_body().dynamic().at(-8.0f + c * 4.0f, 0.5f + r * 1.0f).box(0.5f, 0.5f).build();
        for (int i = 0; i < 90; ++i) w.step(dt);
    }, step2d);
    run_2d("basic", "high_mass_ratio_100x", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        w.create_body().dynamic().at(0, 0.5f).box(0.6f, 0.5f).mass(1.0f).build();
        w.create_body().dynamic().at(0, 1.55f).box(0.6f, 0.5f).mass(100.0f).build();
    }, step2d);
    run_2d("basic", "capsule_tumbler_60", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(15, 0.5f).build();
        w.create_body().static_body().at(-6, 5).box(0.5f, 6).build();
        w.create_body().static_body().at(6, 5).box(0.5f, 6).build();
        for (int i = 0; i < 60; ++i)
            w.create_body().dynamic().at(-4.5f + (i % 10) * 1.0f, 1.0f + (i / 10) * 1.2f).capsule(0.25f, 0.35f).build();
    }, step2d);

    // 2. Dense Collision (5)
    run_2d("dense", "circle_pile_400", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(12, 0.5f).build();
        w.create_body().static_body().at(-9, 10).box(0.5f, 12).build();
        w.create_body().static_body().at(9, 10).box(0.5f, 12).build();
        for (int i = 0; i < 400; ++i)
            w.create_body().dynamic().at(-7.5f + (i % 20) * 0.78f, 0.5f + (i / 20) * 0.78f).circle(0.35f).build();
    }, step2d);
    run_2d("dense", "box_pile_200", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(14, 0.5f).build();
        w.create_body().static_body().at(-10, 10).box(0.5f, 12).build();
        w.create_body().static_body().at(10, 10).box(0.5f, 12).build();
        for (int i = 0; i < 200; ++i)
            w.create_body().dynamic().at(-8.0f + (i % 16) * 1.05f, 0.6f + (i / 16) * 1.05f).box(0.45f, 0.45f).build();
    }, step2d);
    run_2d("dense", "flat_circles_300", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(120, 0.5f).build();
        for (int i = 0; i < 300; ++i)
            w.create_body().dynamic().at(-100.0f + i * 0.75f, 0.4f).circle(0.35f).build();
    }, step2d);
    run_2d("dense", "pyramid_120", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(30, 0.5f).build();
        for (int row = 0; row < 15; ++row)
            for (int col = 0; col < 15 - row; ++col)
                w.create_body().dynamic().at((col - (14 - row) * 0.5f) * 1.02f, 0.5f + row * 1.0f).box(0.48f, 0.48f).build();
    }, step2d);
    run_2d("dense", "mixed_shapes_150", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(14, 0.5f).build();
        for (int i = 0; i < 150; ++i) {
            const float x = -7.0f + (i % 15) * 1.0f;
            const float y = 0.6f + (i / 15) * 1.1f;
            if (i % 3 == 0) w.create_body().dynamic().at(x, y).circle(0.35f).build();
            else if (i % 3 == 1) w.create_body().dynamic().at(x, y).box(0.35f, 0.35f).build();
            else w.create_body().dynamic().at(x, y).capsule(0.22f, 0.25f).build();
        }
    }, step2d);

    // 3. Joints (5)
    run_2d("joints", "revolute_chain_40", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 20).circle(0.2f).build();
        for (int i = 1; i <= 40; ++i) {
            auto &link = w.create_body().dynamic().at(i * 0.6f, 20.0f).box(0.3f, 0.1f).build();
            w.add_hinge_joint_at(*prev, link, {(i - 0.5f) * 0.6f, 20.0f});
            prev = &link;
        }
    }, step2d);
    run_2d("joints", "distance_bridge_30", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 5).circle(0.2f).build();
        for (int i = 1; i <= 30; ++i) {
            auto &plank = w.create_body().dynamic().at(i * 0.8f, 5.0f).box(0.38f, 0.12f).build();
            w.add_distance_joint(*prev, plank, 0.8f);
            prev = &plank;
        }
        auto &end = w.create_body().static_body().at(31 * 0.8f, 5).circle(0.2f).build();
        w.add_distance_joint(*prev, end, 0.8f);
    }, step2d);
    run_2d("joints", "weld_cantilever_20", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 5).box(0.4f, 0.4f).build();
        for (int i = 1; i <= 20; ++i) {
            auto &seg = w.create_body().dynamic().at(i * 0.8f, 5.0f).box(0.4f, 0.2f).build();
            w.add_weld_joint_at(*prev, seg, {(i - 0.5f) * 0.8f, 5.0f});
            prev = &seg;
        }
    }, step2d);
    run_2d("joints", "prismatic_pistons_25", [&](auto &w) {
        for (int i = 0; i < 25; ++i) {
            auto &base = w.create_body().static_body().at(i * 2.0f, 0).box(0.3f, 0.3f).build();
            auto &slider = w.create_body().dynamic().at(i * 2.0f, 1.0f).box(0.3f, 0.3f).build();
            auto &pj = w.add_prismatic_joint_at(base, slider, {i * 2.0f, 0.5f}, {0, 1});
            pj.enable_limit = true;
            pj.lower_translation = -0.5f;
            pj.upper_translation = 1.5f;
        }
    }, step2d);
    run_2d("joints", "breakable_grid_20", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 10).circle(0.2f).build();
        for (int i = 1; i <= 20; ++i) {
            auto &b = w.create_body().dynamic().at(i * 0.6f, 10.0f).circle(0.25f).build();
            auto &j = w.add_distance_joint(*prev, b, 0.6f);
            j.break_force = 2500.0f;
            prev = &b;
        }
    }, step2d);

    // 4. CCD (4)
    run_2d("ccd", "fast_bullets_100", [&](auto &w) {
        w.create_body().static_body().at(15, 0).box(0.15f, 40).build();
        for (int i = 0; i < 100; ++i)
            w.create_body().dynamic().at(0, -15.0f + i * 0.3f).circle(0.1f).velocity(180.0f, 0.0f).bullet(true).build();
    }, step2d);
    run_2d("ccd", "fast_boxes_thin_walls", [&](auto &w) {
        for (int wall = 0; wall < 5; ++wall)
            w.create_body().static_body().at(8.0f + wall * 4.0f, 0).box(0.08f, 20).build();
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(0, -8.0f + i * 0.4f).box(0.15f, 0.15f).velocity(120.0f, 0.0f).bullet(true).build();
    }, step2d);
    run_2d("ccd", "bullet_vs_dynamic_cluster", [&](auto &w) {
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(10.0f + (i % 5) * 0.8f, -4.0f + (i / 5) * 0.9f).box(0.35f, 0.35f).build();
        for (int i = 0; i < 10; ++i)
            w.create_body().dynamic().at(-2.0f, -3.0f + i * 0.7f).circle(0.15f).velocity(140.0f, 0.0f).bullet(true).build();
    }, step2d);
    run_2d("ccd", "spinning_rod_ccd", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(30, 0.5f).build();
        for (int i = 0; i < 20; ++i) {
            auto &rod = w.create_body().dynamic().at(-10.0f + i * 1.1f, 4.0f).box(0.6f, 0.08f).velocity(0, -40.0f).bullet(true).build();
            rod.angular_velocity = 25.0f;
        }
    }, step2d);

    // 5. Spatial Queries (5)
    run_2d("queries", "raycast_multidir_256", [&](auto &w) {
        for (int i = 0; i < 400; ++i)
            w.create_body().static_body().at((i % 20) * 2.0f, (i / 20) * 2.0f).box(0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        for (int r = 0; r < 256; ++r) {
            const float a = r * 0.02454369f;
            (void)w.raycast({20.0f, 20.0f}, {std::cos(a), std::sin(a)}, 40.0f);
        }
    });
    run_2d("queries", "raycast_repeated_256", [&](auto &w) {
        for (int i = 0; i < 400; ++i)
            w.create_body().static_body().at((i % 20) * 2.0f, (i / 20) * 2.0f).box(0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        for (int r = 0; r < 256; ++r)
            (void)w.raycast({-2.0f, 10.0f}, {1.0f, 0.0f}, 50.0f);
    });
    run_2d("queries", "raycast_all_non_alloc_64", [&](auto &w) {
        for (int i = 0; i < 200; ++i)
            w.create_body().static_body().at(i * 1.2f, 0.0f).circle(0.4f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        std::array<physics2d::RaycastHit, 32> buf{};
        for (int r = 0; r < 64; ++r)
            (void)physics2d::raycast_all(w, {-2.0f, 0.0f}, {1.0f, 0.0f}, 250.0f, std::span{buf});
    });
    run_2d("queries", "circle_cast_64", [&](auto &w) {
        for (int i = 0; i < 256; ++i)
            w.create_body().static_body().at((i % 16) * 2.5f, (i / 16) * 2.5f).box(0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        for (int r = 0; r < 64; ++r)
            (void)physics2d::circle_cast(w, {-2.0f, (r % 16) * 2.5f}, 0.35f, {45.0f, 0.0f}, 1.0f);
    });
    run_2d("queries", "overlap_aabb_128", [&](auto &w) {
        for (int i = 0; i < 400; ++i)
            w.create_body().static_body().at((i % 20) * 2.0f, (i / 20) * 2.0f).box(0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        for (int r = 0; r < 128; ++r) {
            const float x = (r % 16) * 2.0f;
            const float y = (r / 16) * 2.0f;
            (void)w.query_aabb({{x, y}, {x + 4.0f, y + 4.0f}});
        }
    });

    // 6. Tilemap / Mesh / Static Obstacles (3)
    run_2d("tilemap", "static_obstacles_1000", [&](auto &w) {
        for (int i = 0; i < 1000; ++i)
            w.create_body().static_body().at((i % 40) * 2.0f, (i / 40) * 2.0f).box(0.4f, 0.4f).build();
        for (int i = 0; i < 20; ++i)
            w.create_body().dynamic().at(i * 3.0f, 60.0f).circle(0.35f).build();
    }, step2d);
    run_2d("tilemap", "tilemap_merged_64x16", [&](auto &w) {
        physics2d::TilemapCollider2D tm(64, 16, {1.0f, 1.0f});
        for (int x = 0; x < 64; ++x) tm.set_tile(x, 0, true);
        for (int x = 10; x < 50; x += 4) { tm.set_tile(x, 4, true); tm.set_tile(x + 1, 4, true); }
        tm.build(w);
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(5.0f + i * 1.2f, 8.0f).circle(0.35f).build();
    }, step2d);
    run_2d("tilemap", "chain_terrain_200_edges", [&](auto &w) {
        std::vector<math::Vec2> pts;
        pts.reserve(201);
        for (int i = 0; i <= 200; ++i)
            pts.push_back({i * 0.5f, std::sin(i * 0.2f) * 1.2f});
        w.create_body().static_body().chain(pts).build();
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(5.0f + i * 2.0f, 5.0f).circle(0.35f).build();
    }, step2d);

    // 7. Character Controller 2D (3)
    {
        physics2d::CharacterController2D cc{};
        run_2d("character", "char2d_flat_steps", [&](auto &w) {
            w.create_body().static_body().at(0, -0.5f).box(100, 0.5f).build();
            for (int i = 0; i < 20; ++i)
                w.create_body().static_body().at(3.0f + i * 3.0f, 0.1f).box(0.8f, 0.1f).build();
            cc = physics2d::CharacterController2D::create().at(0, 1.2f).capsule(0.3f, 1.4f).step_height(0.35f).build();
        }, [&](physics2d::World &w, int) {
            (void)cc.move(w, {0.15f, -0.15f});
        });
    }
    {
        std::vector<physics2d::CharacterController2D> crowd;
        run_2d("character", "char2d_crowd_32", [&](auto &w) {
            w.create_body().static_body().at(0, -0.5f).box(100, 0.5f).build();
            crowd.clear();
            for (int i = 0; i < 32; ++i)
                crowd.push_back(physics2d::CharacterController2D::create().at(-16.0f + i * 1.0f, 1.0f).capsule(0.3f, 1.4f).build());
        }, [&](physics2d::World &w, int) {
            for (auto &c : crowd) (void)c.move(w, {0.1f, -0.15f});
        });
    }
    {
        physics2d::CharacterController2D cc{};
        physics2d::Body *plat = nullptr;
        run_2d("character", "char2d_moving_platform", [&](auto &w) {
            plat = &w.create_body().kinematic().at(0, 0).box(4.0f, 0.25f).build();
            cc = physics2d::CharacterController2D::create().at(0, 1.1f).capsule(0.3f, 1.4f).build();
        }, [&](physics2d::World &w, int s) {
            plat->transform.position.x = std::sin(s * 0.1f) * 3.0f;
            w.step(dt);
            (void)cc.move(w, {0.0f, -0.1f});
        });
    }

    // 8. Multithreading 2D (3)
    for (int threads : {1, 2, 4}) {
        const std::string tname = "islands_32_t" + std::to_string(threads);
        core::InternalThreadPool pool(static_cast<std::size_t>(std::max(0, threads - 1)));
        run_2d("multithread", tname.c_str(), [&](auto &w) {
            if (threads > 1)
                w.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
            for (int isl = 0; isl < 32; ++isl) {
                const float ox = isl * 10.0f;
                w.create_body().static_body().at(ox, -0.5f).box(3.5f, 0.5f).build();
                for (int b = 0; b < 8; ++b)
                    w.create_body().dynamic().at(ox + (b % 4) * 0.8f - 1.2f, 0.6f + (b / 4) * 0.9f).circle(0.35f).build();
            }
        }, step2d);
    }

    // 9. Large-Scale Stress 2D (4)
    run_2d("stress", "free_motion_10k", [&](auto &w) {
        w.mutable_config().gravity = {0, 0};
        const int n = quick ? 2000 : 10000;
        for (int i = 0; i < n; ++i)
            w.create_body().dynamic().at((i % 100) * 4.0f, (i / 100) * 4.0f).circle(0.35f).velocity(1.0f, 0.5f).build();
    }, step2d, quick ? 3 : 8);
    {
        std::vector<physics2d::Body *> static_movers;
        run_2d("stress", "static_100k_incremental_sync", [&](auto &w) {
            w.mutable_config().track_direct_field_writes = false;
            static_movers.clear();
            const int n = quick ? 10000 : 100000;
            for (int i = 0; i < n; ++i) {
                auto &b = w.create_body().static_body().at((i % 320) * 2.5f, (i / 320) * 2.5f).box(0.4f, 0.4f).build();
                if (i < 10)
                    static_movers.push_back(&b);
            }
            w.create_body().dynamic().at(10.0f, 12.0f).circle(0.35f).build();
            w.step(dt);
        }, [&](physics2d::World &w, int step_idx) {
            for (std::size_t k = 0; k < static_movers.size(); ++k) {
                const float dx = ((step_idx & 1) == 0 ? 0.02f : -0.02f);
                const auto p = static_movers[k]->transform.position;
                static_movers[k]->set_position({p.x + dx, p.y});
            }
            w.step(dt);
        }, quick ? 6 : 20);
    }
    run_2d("stress", "dense_circles_1000", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        w.create_body().static_body().at(-16, 15).box(0.5f, 18).build();
        w.create_body().static_body().at(16, 15).box(0.5f, 18).build();
        const int n = quick ? 300 : 1000;
        for (int i = 0; i < n; ++i)
            w.create_body().dynamic().at(-14.0f + (i % 32) * 0.9f, 0.5f + (i / 32) * 0.9f).circle(0.35f).build();
    }, step2d, quick ? 4 : 10);
    run_2d("stress", "raycast_1000_on_10k_static", [&](auto &w) {
        const int n = quick ? 2000 : 10000;
        for (int i = 0; i < n; ++i)
            w.create_body().static_body().at((i % 100) * 2.5f, (i / 100) * 2.5f).box(0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics2d::World &w, int) {
        const int rays = quick ? 200 : 1000;
        for (int r = 0; r < rays; ++r) {
            const float a = r * 0.00628318f;
            (void)w.raycast({125.0f, 125.0f}, {std::cos(a), std::sin(a)}, 150.0f);
        }
    }, quick ? 3 : 6);

    // 10. Memory & Stability 2D (3)
    run_2d("memory", "steady_state_zero_alloc_stack", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        for (int i = 0; i < 8; ++i)
            w.create_body().dynamic().at(0, 0.5f + i * 1.0f).box(0.5f, 0.5f).build();
        for (int i = 0; i < 60; ++i) w.step(dt);
    }, step2d);
    run_2d("memory", "churn_create_destroy_50", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    }, [&](physics2d::World &w, int s) {
        std::vector<physics2d::World::BodyId> ids;
        for (int i = 0; i < 20; ++i)
            ids.push_back(w.id(w.create_body().dynamic().at(-5.0f + i * 0.5f, 3.0f + (s % 3)).circle(0.2f).build()));
        w.step(dt);
        for (auto id : ids)
            if (auto *b = w.body(id)) w.destroy_body(*b);
    });
    run_2d("memory", "snapshot_save_restore_cycle", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
        for (int i = 0; i < 50; ++i)
            w.create_body().dynamic().at(-8.0f + (i % 10) * 1.6f, 1.0f + (i / 10) * 1.2f).circle(0.35f).build();
    }, [&](physics2d::World &w, int) {
        auto snap = tools::save_state(w, tools::SnapshotKind::Rollback);
        w.step(dt);
        tools::restore_state(w, snap);
        w.step(dt);
    });

    // ===================== 3D SCENARIOS (41..80) =====================
    // 1. Basic Rigid 3D (5)
    run_3d("basic", "free_motion_500", [&](auto &w) {
        w.mutable_config().gravity = {0, 0, 0};
        for (int i = 0; i < 500; ++i) {
            auto &b = w.create_body().dynamic().at((i % 10) * 3.0f, ((i / 10) % 10) * 3.0f, (i / 100) * 3.0f).sphere(0.35f).build();
            b.velocity = {1.0f, 0.5f, -0.5f};
        }
    }, step3d);
    run_3d("basic", "box_stack_10", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int i = 0; i < 10; ++i)
            w.create_body().dynamic().at(0, 0.5f + i * 1.01f, 0).box(0.5f, 0.5f, 0.5f).build();
    }, step3d);
    run_3d("basic", "sleeping_stacks_4x6", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(30, 0.5f, 30).build();
        for (int c = 0; c < 4; ++c)
            for (int r = 0; r < 6; ++r)
                w.create_body().dynamic().at(-6.0f + c * 4.0f, 0.5f + r * 1.0f, 0).box(0.5f, 0.5f, 0.5f).build();
        for (int i = 0; i < 90; ++i) w.step(dt);
    }, step3d);
    run_3d("basic", "high_mass_ratio_100x", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        w.create_body().dynamic().at(0, 0.5f, 0).box(0.6f, 0.5f, 0.6f).mass(1.0f).build();
        w.create_body().dynamic().at(0, 1.55f, 0).box(0.6f, 0.5f, 0.6f).mass(100.0f).build();
    }, step3d);
    run_3d("basic", "capsule_drop_40", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(-4.0f + (i % 8) * 1.1f, 1.0f + (i / 8) * 1.4f, 0).capsule(0.25f, 0.4f).build();
    }, step3d);

    // 2. Dense Collision 3D (5)
    run_3d("dense", "sphere_pile_250", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(12, 0.5f, 12).build();
        for (int i = 0; i < 250; ++i)
            w.create_body().dynamic().at(-3.0f + (i % 7) * 0.9f, 0.5f + (i / 49) * 0.9f, -3.0f + ((i / 7) % 7) * 0.9f).sphere(0.38f).build();
    }, step3d);
    run_3d("dense", "box_pile_125", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(12, 0.5f, 12).build();
        for (int i = 0; i < 125; ++i)
            w.create_body().dynamic().at(-2.2f + (i % 5) * 1.05f, 0.55f + (i / 25) * 1.05f, -2.2f + ((i / 5) % 5) * 1.05f).box(0.45f, 0.45f, 0.45f).build();
    }, step3d);
    run_3d("dense", "flat_spheres_200", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(40, 0.5f, 40).build();
        for (int i = 0; i < 200; ++i)
            w.create_body().dynamic().at(-14.0f + (i % 20) * 1.5f, 0.45f, -7.0f + (i / 20) * 1.5f).sphere(0.38f).build();
    }, step3d);
    run_3d("dense", "box_wall_64", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 8; ++c)
                w.create_body().dynamic().at(-4.0f + c * 1.02f, 0.5f + r * 1.01f, 0).box(0.48f, 0.48f, 0.48f).build();
    }, step3d);
    run_3d("dense", "mixed_3d_90", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(16, 0.5f, 16).build();
        for (int i = 0; i < 90; ++i) {
            const float x = -4.0f + (i % 6) * 1.4f;
            const float y = 0.6f + (i / 18) * 1.3f;
            const float z = -2.0f + ((i / 6) % 3) * 1.5f;
            if (i % 3 == 0) w.create_body().dynamic().at(x, y, z).sphere(0.38f).build();
            else if (i % 3 == 1) w.create_body().dynamic().at(x, y, z).box(0.4f, 0.4f, 0.4f).build();
            else w.create_body().dynamic().at(x, y, z).capsule(0.24f, 0.3f).build();
        }
    }, step3d);

    // 3. Joints 3D (5)
    run_3d("joints", "spherical_chain_25", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 18, 0).sphere(0.2f).build();
        for (int i = 1; i <= 25; ++i) {
            auto &link = w.create_body().dynamic().at(i * 0.6f, 18, 0).box(0.3f, 0.12f, 0.12f).build();
            w.add_ball_socket_joint_at(*prev, link, {(i - 0.5f) * 0.6f, 18, 0});
            prev = &link;
        }
    }, step3d);
    run_3d("joints", "hinge_chain_20", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 15, 0).box(0.2f, 0.2f, 0.2f).build();
        for (int i = 1; i <= 20; ++i) {
            auto &link = w.create_body().dynamic().at(i * 0.7f, 15, 0).box(0.32f, 0.12f, 0.2f).build();
            w.add_hinge_joint_at(*prev, link, {(i - 0.5f) * 0.7f, 15, 0}, {0, 0, 1});
            prev = &link;
        }
    }, step3d);
    run_3d("joints", "distance_net_25", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 10, 0).sphere(0.2f).build();
        for (int i = 1; i <= 25; ++i) {
            auto &b = w.create_body().dynamic().at(i * 0.7f, 10, 0).sphere(0.25f).build();
            w.add_distance_joint(*prev, b, 0.7f);
            prev = &b;
        }
    }, step3d);
    run_3d("joints", "slider_pistons_20", [&](auto &w) {
        for (int i = 0; i < 20; ++i) {
            auto &base = w.create_body().static_body().at(i * 2.0f, 0, 0).box(0.3f, 0.3f, 0.3f).build();
            auto &sl = w.create_body().dynamic().at(i * 2.0f, 1.0f, 0).box(0.3f, 0.3f, 0.3f).build();
            auto &pj = w.add_prismatic_joint_at(base, sl, {i * 2.0f, 0.5f, 0}, {0, 1, 0});
            pj.enable_limit = true;
            pj.lower_translation = -0.5f;
            pj.upper_translation = 1.5f;
        }
    }, step3d);
    run_3d("joints", "fixed_cantilever_15", [&](auto &w) {
        auto *prev = &w.create_body().static_body().at(0, 5, 0).box(0.4f, 0.4f, 0.4f).build();
        for (int i = 1; i <= 15; ++i) {
            auto &b = w.create_body().dynamic().at(i * 0.8f, 5, 0).box(0.4f, 0.2f, 0.2f).build();
            w.add_weld_joint_at(*prev, b, {(i - 0.5f) * 0.8f, 5, 0});
            prev = &b;
        }
    }, step3d);

    // 4. CCD 3D (4)
    run_3d("ccd", "fast_spheres_60", [&](auto &w) {
        w.create_body().static_body().at(15, 0, 0).box(0.15f, 20, 20).build();
        for (int i = 0; i < 60; ++i) {
            auto &b = w.create_body().dynamic().at(0, -6.0f + (i % 10) * 1.2f, -3.0f + (i / 10) * 1.0f).sphere(0.12f).bullet(true).build();
            b.velocity = {160.0f, 0, 0};
        }
    }, step3d);
    run_3d("ccd", "fast_boxes_thin_wall", [&](auto &w) {
        w.create_body().static_body().at(12, 0, 0).box(0.08f, 20, 20).build();
        for (int i = 0; i < 30; ++i) {
            auto &b = w.create_body().dynamic().at(0, -5.0f + (i % 6) * 1.6f, -2.0f + (i / 6) * 1.0f).box(0.15f, 0.15f, 0.15f).bullet(true).build();
            b.velocity = {130.0f, 0, 0};
        }
    }, step3d);
    run_3d("ccd", "bullet_vs_dynamic_3d", [&](auto &w) {
        for (int i = 0; i < 27; ++i)
            w.create_body().dynamic().at(10.0f + (i % 3) * 1.0f, -1.0f + ((i / 3) % 3) * 1.0f, -1.0f + (i / 9) * 1.0f).box(0.4f, 0.4f, 0.4f).build();
        for (int i = 0; i < 9; ++i) {
            auto &b = w.create_body().dynamic().at(-2.0f, -1.0f + (i % 3) * 1.0f, -1.0f + (i / 3) * 1.0f).sphere(0.15f).bullet(true).build();
            b.velocity = {120.0f, 0, 0};
        }
    }, step3d);
    run_3d("ccd", "fast_capsule_sweeps", [&](auto &w) {
        w.create_body().static_body().at(10, 0, 0).box(0.12f, 20, 20).build();
        for (int i = 0; i < 20; ++i) {
            auto &b = w.create_body().dynamic().at(0, -4.0f + i * 0.45f, 0).capsule(0.12f, 0.25f).bullet(true).build();
            b.velocity = {110.0f, 0, 0};
        }
    }, step3d);

    // 5. Spatial Queries 3D (5)
    run_3d("queries", "raycast_multidir_256", [&](auto &w) {
        for (int i = 0; i < 343; ++i)
            w.create_body().static_body().at((i % 7) * 2.5f, ((i / 7) % 7) * 2.5f, (i / 49) * 2.5f).box(0.45f, 0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        for (int r = 0; r < 256; ++r) {
            const float a = r * 0.02454369f;
            (void)w.raycast({8.0f, 8.0f, 8.0f}, {std::cos(a), 0.1f, std::sin(a)}, 25.0f);
        }
    });
    run_3d("queries", "raycast_all_non_alloc_64", [&](auto &w) {
        for (int i = 0; i < 120; ++i)
            w.create_body().static_body().at(i * 1.2f, 0, 0).sphere(0.4f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        std::array<physics3d::RaycastHit, 32> buf{};
        for (int r = 0; r < 64; ++r)
            (void)physics3d::raycast_all(w, {-2, 0, 0}, {1, 0, 0}, 160.0f, std::span{buf});
    });
    run_3d("queries", "sphere_cast_64", [&](auto &w) {
        for (int i = 0; i < 216; ++i)
            w.create_body().static_body().at((i % 6) * 2.5f, ((i / 6) % 6) * 2.5f, (i / 36) * 2.5f).box(0.45f, 0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        for (int r = 0; r < 64; ++r)
            (void)physics3d::sphere_cast(w, {-2.0f, (r % 6) * 2.5f, (r / 12) * 2.5f}, 0.35f, {25, 0, 0}, 1.0f);
    });
    run_3d("queries", "box_cast_64", [&](auto &w) {
        for (int i = 0; i < 216; ++i)
            w.create_body().static_body().at((i % 6) * 2.5f, ((i / 6) % 6) * 2.5f, (i / 36) * 2.5f).box(0.45f, 0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        for (int r = 0; r < 64; ++r)
            (void)physics3d::box_cast(w, {0.3f, 0.3f, 0.3f}, {{-2.0f, (r % 6) * 2.5f, (r / 12) * 2.5f}, {}}, {25, 0, 0}, 1.0f);
    });
    run_3d("queries", "overlap_aabb_128", [&](auto &w) {
        for (int i = 0; i < 343; ++i)
            w.create_body().static_body().at((i % 7) * 2.5f, ((i / 7) % 7) * 2.5f, (i / 49) * 2.5f).box(0.45f, 0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        for (int r = 0; r < 128; ++r) {
            const float x = (r % 6) * 2.5f;
            (void)w.query_aabb({{x, 0, 0}, {x + 4.0f, 4.0f, 4.0f}});
        }
    });

    // 6. Mesh & Terrain 3D (3)
    run_3d("mesh", "triangle_mesh_512_tris", [&](auto &w) {
        auto mesh = make_grid_mesh_3d(16, 16, 1.0f);
        w.create_body().static_body().at(0, 0, 0).mesh(std::move(mesh.vertices), std::move(mesh.triangles)).build();
        for (int i = 0; i < 25; ++i)
            w.create_body().dynamic().at(-4.0f + (i % 5) * 2.0f, 3.0f, -4.0f + (i / 5) * 2.0f).sphere(0.35f).build();
    }, step3d);
    run_3d("mesh", "heightfield_32x32", [&](auto &w) {
        auto hf = make_heightfield_3d(32, 32);
        w.create_body().static_body().at(-16.0f, 0, -16.0f).heightfield(32, 32, 1.0f, hf).build();
        for (int i = 0; i < 30; ++i)
            w.create_body().dynamic().at(-5.0f + (i % 6) * 2.0f, 3.0f, -5.0f + (i / 6) * 2.0f).box(0.4f, 0.4f, 0.4f).build();
    }, step3d);
    run_3d("mesh", "static_obstacles_1000", [&](auto &w) {
        for (int i = 0; i < 1000; ++i)
            w.create_body().static_body().at((i % 10) * 2.5f, ((i / 10) % 10) * 2.5f, (i / 100) * 2.5f).box(0.4f, 0.4f, 0.4f).build();
        for (int i = 0; i < 20; ++i)
            w.create_body().dynamic().at(i * 1.1f, 30.0f, 5.0f).sphere(0.35f).build();
    }, step3d);

    // 7. Character Controller 3D (3)
    {
        physics3d::CharacterController cc{};
        run_3d("character", "char3d_steps_and_slopes", [&](auto &w) {
            w.create_body().static_body().at(0, -0.5f, 0).box(100, 0.5f, 100).build();
            for (int i = 0; i < 16; ++i)
                w.create_body().static_body().at(3.0f + i * 3.0f, 0.1f, 0).box(0.8f, 0.1f, 4.0f).build();
            cc = physics3d::CharacterController::create().at(0, 1.4f, 0).capsule(0.35f, 1.8f).step_height(0.35f).build();
        }, [&](physics3d::World &w, int) { (void)cc.move(w, {0.15f, -0.15f, 0}); });
    }
    {
        std::vector<physics3d::CharacterController> crowd;
        run_3d("character", "char3d_crowd_24", [&](auto &w) {
            w.create_body().static_body().at(0, -0.5f, 0).box(100, 0.5f, 100).build();
            crowd.clear();
            for (int i = 0; i < 24; ++i)
                crowd.push_back(physics3d::CharacterController::create().at(-12.0f + i * 1.0f, 1.2f, 0).capsule(0.35f, 1.8f).build());
        }, [&](physics3d::World &w, int) {
            for (auto &c : crowd) (void)c.move(w, {0.1f, -0.15f, 0.05f});
        });
    }
    {
        physics3d::CharacterController cc{};
        physics3d::Body *plat = nullptr;
        run_3d("character", "char3d_moving_platform", [&](auto &w) {
            plat = &w.create_body().kinematic().at(0, 0, 0).box(4, 0.25f, 4).build();
            cc = physics3d::CharacterController::create().at(0, 1.3f, 0).capsule(0.35f, 1.8f).build();
        }, [&](physics3d::World &w, int s) {
            plat->transform.position.x = std::sin(s * 0.1f) * 3.0f;
            w.step(dt);
            (void)cc.move(w, {0, -0.1f, 0});
        });
    }

    // 8. Multithreading 3D (3)
    for (int threads : {1, 2, 4}) {
        const std::string tname = "islands_24_t" + std::to_string(threads);
        core::InternalThreadPool pool(static_cast<std::size_t>(std::max(0, threads - 1)));
        run_3d("multithread", tname.c_str(), [&](auto &w) {
            if (threads > 1)
                w.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
            for (int isl = 0; isl < 24; ++isl) {
                const float ox = isl * 12.0f;
                w.create_body().static_body().at(ox, -0.5f, 0).box(3.5f, 0.5f, 3.5f).build();
                for (int b = 0; b < 6; ++b)
                    w.create_body().dynamic().at(ox + (b % 3) * 0.9f - 0.9f, 0.6f + (b / 3) * 0.95f, 0).box(0.4f, 0.4f, 0.4f).build();
            }
        }, step3d);
    }

    // 9. Large-Scale Stress 3D (4)
    run_3d("stress", "free_motion_10k", [&](auto &w) {
        w.mutable_config().gravity = {0, 0, 0};
        const int n = quick ? 2000 : 10000;
        for (int i = 0; i < n; ++i) {
            auto &b = w.create_body().dynamic().at((i % 50) * 4.0f, ((i / 50) % 20) * 4.0f, (i / 1000) * 4.0f).sphere(0.35f).build();
            b.velocity = {1.0f, 0.5f, 0.0f};
        }
    }, step3d, quick ? 3 : 8);
    {
        std::vector<physics3d::Body *> static_movers;
        run_3d("stress", "static_100k_incremental_sync", [&](auto &w) {
            w.mutable_config().track_direct_field_writes = false;
            static_movers.clear();
            const int n = quick ? 10000 : 100000;
            for (int i = 0; i < n; ++i) {
                auto &b = w.create_body().static_body().at((i % 100) * 3.0f, ((i / 100) % 10) * 3.0f, (i / 1000) * 3.0f).box(0.4f, 0.4f, 0.4f).build();
                if (i < 10)
                    static_movers.push_back(&b);
            }
            w.create_body().dynamic().at(10, 40, 10).sphere(0.35f).build();
            w.step(dt);
        }, [&](physics3d::World &w, int step_idx) {
            for (std::size_t k = 0; k < static_movers.size(); ++k) {
                const float dx = ((step_idx & 1) == 0 ? 0.02f : -0.02f);
                const auto p = static_movers[k]->transform.position;
                static_movers[k]->set_position({p.x + dx, p.y, p.z});
            }
            w.step(dt);
        }, quick ? 6 : 20);
    }
    run_3d("stress", "dense_spheres_500", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(16, 0.5f, 16).build();
        const int n = quick ? 180 : 500;
        for (int i = 0; i < n; ++i)
            w.create_body().dynamic().at(-4.0f + (i % 10) * 0.9f, 0.5f + (i / 100) * 0.9f, -4.0f + ((i / 10) % 10) * 0.9f).sphere(0.38f).build();
    }, step3d, quick ? 4 : 8);
    run_3d("stress", "raycast_1000_on_10k_static", [&](auto &w) {
        const int n = quick ? 2000 : 10000;
        for (int i = 0; i < n; ++i)
            w.create_body().static_body().at((i % 50) * 3.0f, ((i / 50) % 10) * 3.0f, (i / 500) * 3.0f).box(0.45f, 0.45f, 0.45f).build();
        w.step(dt);
    }, [&](physics3d::World &w, int) {
        const int rays = quick ? 200 : 1000;
        for (int r = 0; r < rays; ++r) {
            const float a = r * 0.00628318f;
            (void)w.raycast({75.0f, 15.0f, 30.0f}, {std::cos(a), 0.05f, std::sin(a)}, 120.0f);
        }
    }, quick ? 3 : 6);

    // 10. Memory & Stability 3D (3)
    run_3d("memory", "steady_state_zero_alloc_stack", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int i = 0; i < 6; ++i)
            w.create_body().dynamic().at(0, 0.5f + i * 1.0f, 0).box(0.5f, 0.5f, 0.5f).build();
        for (int i = 0; i < 60; ++i) w.step(dt);
    }, step3d);
    run_3d("memory", "churn_create_destroy_40", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    }, [&](physics3d::World &w, int s) {
        std::vector<physics3d::World::BodyId> ids;
        for (int i = 0; i < 16; ++i)
            ids.push_back(w.id(w.create_body().dynamic().at(-4.0f + i * 0.5f, 3.0f + (s % 3), 0).sphere(0.2f).build()));
        w.step(dt);
        for (auto id : ids)
            if (auto *b = w.body(id)) w.destroy_body(*b);
    });
    run_3d("memory", "snapshot_save_restore_cycle", [&](auto &w) {
        w.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
        for (int i = 0; i < 40; ++i)
            w.create_body().dynamic().at(-5.0f + (i % 8) * 1.4f, 1.0f + (i / 8) * 1.2f, 0).sphere(0.35f).build();
    }, [&](physics3d::World &w, int) {
        auto snap = tools::save_state(w, tools::SnapshotKind::Rollback);
        w.step(dt);
        tools::restore_state(w, snap);
        w.step(dt);
    });

    // Print CSV summary.
    std::cout << "index,dim,category,scenario,p50_us,p95_us,p99_us,mean_us,allocs,finite_ok\n";
    int failed = 0;
    for (const auto &r : results) {
        std::cout << r.index << "," << r.dim << "," << r.category << "," << r.name << ","
                  << std::fixed << std::setprecision(2)
                  << r.p50_us << "," << r.p95_us << "," << r.p99_us << "," << r.mean_us << ","
                  << r.steady_allocs << "," << (r.finite_ok ? 1 : 0) << "\n";
        if (!r.finite_ok)
            ++failed;
    }
    std::cout << "# Total scenarios executed: " << results.size() << " (failed quality checks: " << failed << ")\n";
    return failed == 0 ? 0 : 1;
}
