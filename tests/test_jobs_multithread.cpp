#include "butter/butter.h"
#include "butter/core/jobs.h"
#include "butter/tools/snapshot.h"
#include <atomic>
#include <cassert>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

using namespace butter;

namespace {

void case_single_thread_job_system() {
    core::SingleThreadJobSystem jobs;
    std::vector<int> data(128, 0);
    jobs.parallel_for(data.size(), 16, [&](std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i)
            data[i] = static_cast<int>(i * 3 + 1);
    });
    for (std::size_t i = 0; i < data.size(); ++i)
        assert(data[i] == static_cast<int>(i * 3 + 1));
}

void case_internal_thread_pool_parallel_for() {
    core::InternalThreadPool pool(3);
    assert(pool.worker_count() == 4); // 3 background workers + calling thread
    std::vector<int> data(2048, 0);
    pool.parallel_for(data.size(), 32, [&](std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i)
            data[i] = static_cast<int>(i + 7);
    });
    for (std::size_t i = 0; i < data.size(); ++i)
        assert(data[i] == static_cast<int>(i + 7));
}

void case_internal_thread_pool_small_batch() {
    core::InternalThreadPool pool(3);
    std::atomic<int> sum{0};
    pool.parallel_for(5, 8, [&](std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i)
            sum.fetch_add(static_cast<int>(i), std::memory_order_relaxed);
    });
    assert(sum.load() == 10);
}

void case_external_job_system_adapter() {
    int calls = 0;
    core::ExternalJobSystem ext(
        [&](std::size_t count, std::size_t batch, core::JobCallback cb) {
            ++calls;
            for (std::size_t i = 0; i < count; i += batch)
                cb(i, std::min(count, i + batch));
        },
        2);
    std::vector<int> v(40, 0);
    ext.parallel_for(v.size(), 10, [&](std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i)
            v[i] = 1;
    });
    assert(calls == 1);
    assert(std::accumulate(v.begin(), v.end(), 0) == 40);
}

uint64_t run_2d_islands(int threads) {
    physics2d::World world;
    core::InternalThreadPool pool(static_cast<std::size_t>(std::max(0, threads - 1)));
    if (threads > 1)
        world.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
    for (int island = 0; island < 8; ++island) {
        const float ox = island * 10.0f;
        world.create_body().static_body().at(ox, -0.5f).box(3.0f, 0.5f).build();
        for (int row = 0; row < 4; ++row)
            world.create_body().dynamic().at(ox, 0.5f + row * 1.02f).box(0.45f, 0.45f).build();
    }
    for (int i = 0; i < 60; ++i)
        world.step(1.0f / 60.0f);
    return tools::compute_state_hash(world);
}

void case_world2d_parallel_1_vs_2_threads() {
    assert(run_2d_islands(1) == run_2d_islands(2));
}

void case_world2d_parallel_1_vs_4_threads() {
    assert(run_2d_islands(1) == run_2d_islands(4));
}

uint64_t run_3d_islands(int threads) {
    physics3d::World world;
    core::InternalThreadPool pool(static_cast<std::size_t>(std::max(0, threads - 1)));
    if (threads > 1)
        world.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
    for (int island = 0; island < 6; ++island) {
        const float ox = island * 12.0f;
        world.create_body().static_body().at(ox, -0.5f, 0.0f).box(3.0f, 0.5f, 3.0f).build();
        for (int row = 0; row < 3; ++row)
            world.create_body().dynamic().at(ox, 0.6f + row * 1.05f, 0.0f).box(0.45f, 0.45f, 0.45f).build();
    }
    for (int i = 0; i < 45; ++i)
        world.step(1.0f / 60.0f);
    return tools::compute_state_hash(world);
}

void case_world3d_parallel_1_vs_2_threads() {
    assert(run_3d_islands(1) == run_3d_islands(2));
}

void case_world3d_parallel_1_vs_4_threads() {
    assert(run_3d_islands(1) == run_3d_islands(4));
}

void case_batch_raycast_2d_parallel_parity() {
    physics2d::World world;
    for (int x = 0; x < 10; ++x)
        world.create_body().static_body().at(x * 2.0f, 0.0f).box(0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    std::vector<physics2d::RayQuery2D> rays;
    for (int i = 0; i < 40; ++i)
        rays.push_back({{static_cast<float>(i) * 0.45f, 5.0f}, {0.0f, -1.0f}, 10.0f});
    std::vector<std::optional<physics2d::RaycastHit>> serial_out(rays.size());
    std::vector<std::optional<physics2d::RaycastHit>> parallel_out(rays.size());
    physics2d::batch_raycast(world, rays, serial_out, nullptr);
    core::InternalThreadPool pool(3);
    physics2d::batch_raycast(world, rays, parallel_out, &pool);
    for (std::size_t i = 0; i < rays.size(); ++i) {
        assert(serial_out[i].has_value() == parallel_out[i].has_value());
        if (serial_out[i])
            assert(std::abs(serial_out[i]->distance - parallel_out[i]->distance) < 1e-6f);
    }
}

void case_batch_raycast_3d_parallel_parity() {
    physics3d::World world;
    for (int x = 0; x < 8; ++x)
        world.create_body().static_body().at(x * 2.0f, 0.0f, 0.0f).box(0.5f, 0.5f, 0.5f).build();
    world.step(1.0f / 60.0f);
    std::vector<physics3d::RayQuery3D> rays;
    for (int i = 0; i < 32; ++i)
        rays.push_back({{static_cast<float>(i) * 0.45f, 5.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, 10.0f});
    std::vector<std::optional<physics3d::RaycastHit>> serial_out(rays.size());
    std::vector<std::optional<physics3d::RaycastHit>> parallel_out(rays.size());
    physics3d::batch_raycast(world, rays, serial_out, nullptr);
    core::InternalThreadPool pool(3);
    physics3d::batch_raycast(world, rays, parallel_out, &pool);
    for (std::size_t i = 0; i < rays.size(); ++i) {
        assert(serial_out[i].has_value() == parallel_out[i].has_value());
        if (serial_out[i])
            assert(std::abs(serial_out[i]->distance - parallel_out[i]->distance) < 1e-6f);
    }
}

void case_world2d_parallel_island_pile() {
    physics2d::World world;
    core::InternalThreadPool pool(3);
    world.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
    for (int k = 0; k < 6; ++k) {
        world.create_body().static_body().at(k * 12.0f, -0.5f).box(4.0f, 0.5f).build();
        for (int i = 0; i < 6; ++i)
            world.create_body().dynamic().at(k * 12.0f + (i % 3) * 0.9f, 0.6f + (i / 3) * 0.9f).circle(0.35f).build();
    }
    for (int s = 0; s < 90; ++s)
        world.step(1.0f / 60.0f);
    assert(world.body_count() == 42);
}

void case_world3d_parallel_island_pile() {
    physics3d::World world;
    core::InternalThreadPool pool(3);
    world.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);
    for (int k = 0; k < 6; ++k) {
        world.create_body().static_body().at(k * 12.0f, -0.5f, 0.0f).box(4.0f, 0.5f, 4.0f).build();
        for (int i = 0; i < 4; ++i)
            world.create_body().dynamic().at(k * 12.0f + (i % 2) * 0.9f, 0.6f + (i / 2) * 0.9f, 0.0f).sphere(0.35f).build();
    }
    for (int s = 0; s < 60; ++s)
        world.step(1.0f / 60.0f);
    assert(world.body_count() == 30);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"single_thread_job_system", case_single_thread_job_system},
        {"internal_thread_pool_parallel_for", case_internal_thread_pool_parallel_for},
        {"internal_thread_pool_small_batch", case_internal_thread_pool_small_batch},
        {"external_job_system_adapter", case_external_job_system_adapter},
        {"world2d_parallel_1_vs_2_threads", case_world2d_parallel_1_vs_2_threads},
        {"world2d_parallel_1_vs_4_threads", case_world2d_parallel_1_vs_4_threads},
        {"world3d_parallel_1_vs_2_threads", case_world3d_parallel_1_vs_2_threads},
        {"world3d_parallel_1_vs_4_threads", case_world3d_parallel_1_vs_4_threads},
        {"batch_raycast_2d_parallel_parity", case_batch_raycast_2d_parallel_parity},
        {"batch_raycast_3d_parallel_parity", case_batch_raycast_3d_parallel_parity},
        {"world2d_parallel_island_pile", case_world2d_parallel_island_pile},
        {"world3d_parallel_island_pile", case_world3d_parallel_island_pile},
    };
    int ran = 0;
    for (const auto &c : cases) {
        if (!only.empty() && only != c.name)
            continue;
        c.fn();
        ++ran;
    }
    assert(ran > 0);
    return 0;
}
