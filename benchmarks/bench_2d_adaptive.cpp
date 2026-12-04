#include "../tests/test_2d_scene_registry.h"
#include "task_pool.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using namespace butter::physics2d;

struct BenchOptions {
    std::string scene{"all"};
    int frames{300};
    int warmup{60};
    int substeps{4};
    int iterations{8};
    bool lightweight{true};
    bool awake{false};
    bool profile{false};
    bool adaptive{false};
    bool analytic{false};
    bool gating{false};
    int slow_substeps{1};
    bool json{false};
    int threads{0};
};

static double percentile(std::vector<double> values, double p) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const double idx = p * double(values.size() - 1);
    const std::size_t lo = static_cast<std::size_t>(idx);
    const std::size_t hi = std::min(lo + 1, values.size() - 1);
    const double t = idx - double(lo);
    return values[lo] * (1.0 - t) + values[hi] * t;
}

struct SceneResult {
    std::string name;
    double p50_ms{}, p95_ms{}, p99_ms{}, max_ms{}, avg_ms{};
    double det_ms{}, vel_ms{}, pos_ms{}, ccd_ms{}, sleep_ms{}, cache_ms{};
    double act_ms{}, sw_ms{};
    std::size_t contact_visits{};
    double ns_per_visit{};
    float max_penetration{};
    float height_drift_pct{};
    std::size_t fast_islands{}, slow_islands{}, analytic_islands{}, analytic_fallbacks{};
    std::size_t gated_narrow{}, gated_ccd{}, toi_refreshes{}, ccd_impacts{};
    int first_sleep_frame{-1};
    float pre_sleep_max_v{}, pre_sleep_max_w{};
    float proj_final_vx{};
};

static SceneResult run_scene(const std::string &name, const BenchOptions &opt, TaskPool *pool) {
    World::Config cfg;
    cfg.substeps = opt.substeps;
    cfg.solver_iterations = opt.iterations;
    cfg.lightweight_substeps = opt.lightweight;
    cfg.single_detect = true;
    cfg.track_direct_field_writes = false;
    cfg.detailed_profiling = opt.profile;
    cfg.adaptive.enabled = opt.adaptive;
    cfg.adaptive.fast_substeps = opt.substeps;
    cfg.adaptive.slow_substeps = opt.slow_substeps;
    cfg.adaptive.analytic_load_warmstart = opt.analytic;
    cfg.adaptive.motion_gated_detection = opt.gating;
    if (pool) {
        cfg.parallel_for = [pool](std::size_t count, const std::function<void(std::size_t)> &fn) {
            pool->run(count, fn);
        };
    }

    World world(cfg);
    auto handle = scenes::build_scene(name, world);
    const float dt = 1.0f / 60.0f;

    auto keep_awake = [&]() {
        if (!opt.awake) return;
        for (Body *b : handle.tracked_bodies) {
            if (b->sleeping) b->wake();
            b->sleep_counter = 0;
        }
    };

    SceneResult r;
    r.name = name;

    auto check_sleep_state = [&](int global_frame) {
        if (r.first_sleep_frame >= 0 || handle.tracked_bodies.empty()) return;
        bool all_asleep = true;
        float mv = 0.0f, mw = 0.0f;
        for (const Body *b : handle.tracked_bodies) {
            if (!b->sleeping) all_asleep = false;
            mv = std::max(mv, b->velocity.length());
            mw = std::max(mw, std::abs(b->angular_velocity));
        }
        if (all_asleep) {
            r.first_sleep_frame = global_frame;
        } else {
            r.pre_sleep_max_v = mv;
            r.pre_sleep_max_w = mw;
        }
    };

    for (int f = 0; f < opt.warmup; ++f) {
        keep_awake();
        world.step(dt);
        check_sleep_state(f);
    }

    std::vector<double> frame_ms;
    frame_ms.reserve(std::size_t(opt.frames));

    double sum_det = 0, sum_vel = 0, sum_pos = 0, sum_ccd = 0, sum_sleep = 0, sum_cache = 0;
    double sum_act = 0, sum_sw = 0;
    std::size_t sum_visits = 0;

    for (int f = 0; f < opt.frames; ++f) {
        keep_awake();
        const auto t0 = std::chrono::steady_clock::now();
        world.step(dt);
        const auto t1 = std::chrono::steady_clock::now();
        check_sleep_state(opt.warmup + f);
        const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        frame_ms.push_back(ms);

        const auto &st = world.step_statistics();
        sum_det += st.detection_ms;
        sum_vel += st.velocity_ms;
        sum_pos += st.position_ms;
        sum_ccd += st.ccd_ms;
        sum_sleep += st.sleeping_ms;
        sum_cache += st.cache_ms;
        sum_act += st.activity_ms;
        sum_sw += st.bucket_switch_ms;
        sum_visits += st.contact_visits;
        r.max_penetration = std::max(r.max_penetration, st.max_penetration);
        r.fast_islands += st.fast_islands;
        r.slow_islands += st.slow_islands;
        r.analytic_islands += st.analytic_islands;
        r.analytic_fallbacks += st.analytic_fallbacks;
        r.gated_narrow += st.gated_narrow_skips;
        r.gated_ccd += st.gated_ccd_skips;
        r.toi_refreshes += st.toi_refresh_windows;
        r.ccd_impacts += std::size_t(std::max(0, world.ccd_statistics().impacts));
    }

    const double inv_n = 1.0 / double(std::max(1, opt.frames));
    r.p50_ms = percentile(frame_ms, 0.50);
    r.p95_ms = percentile(frame_ms, 0.95);
    r.p99_ms = percentile(frame_ms, 0.99);
    r.max_ms = frame_ms.empty() ? 0.0 : *std::max_element(frame_ms.begin(), frame_ms.end());
    r.avg_ms = std::accumulate(frame_ms.begin(), frame_ms.end(), 0.0) * inv_n;
    r.det_ms = sum_det * inv_n;
    r.vel_ms = sum_vel * inv_n;
    r.pos_ms = sum_pos * inv_n;
    r.ccd_ms = sum_ccd * inv_n;
    r.sleep_ms = sum_sleep * inv_n;
    r.cache_ms = sum_cache * inv_n;
    r.act_ms = sum_act * inv_n;
    r.sw_ms = sum_sw * inv_n;
    r.contact_visits = sum_visits / std::size_t(std::max(1, opt.frames));
    r.ns_per_visit = sum_visits > 0 ? ((sum_vel + sum_pos) * 1e6 / double(sum_visits)) : 0.0;
    if (handle.has_top_height_metric && handle.top_body && handle.expected_top_y > 0.0f) {
        r.height_drift_pct =
            std::abs(handle.top_body->transform.position.y - handle.expected_top_y) /
            handle.expected_top_y * 100.0f;
    }
    if (handle.projectile)
        r.proj_final_vx = handle.projectile->velocity.x;
    return r;
}

int main(int argc, char **argv) {
    BenchOptions opt;
    for (int i = 1; i < argc; ++i) {
        auto arg = std::string(argv[i]);
        auto next = [&]() -> std::string { return (i + 1 < argc) ? std::string(argv[++i]) : ""; };
        if (arg == "--scene") opt.scene = next();
        else if (arg == "--frames") opt.frames = std::stoi(next());
        else if (arg == "--warmup") opt.warmup = std::stoi(next());
        else if (arg == "--substeps") opt.substeps = std::stoi(next());
        else if (arg == "--iterations") opt.iterations = std::stoi(next());
        else if (arg == "--lightweight") opt.lightweight = std::stoi(next()) != 0;
        else if (arg == "--awake") opt.awake = std::stoi(next()) != 0;
        else if (arg == "--profile") opt.profile = std::stoi(next()) != 0;
        else if (arg == "--adaptive") opt.adaptive = std::stoi(next()) != 0;
        else if (arg == "--analytic") opt.analytic = std::stoi(next()) != 0;
        else if (arg == "--gating") opt.gating = std::stoi(next()) != 0;
        else if (arg == "--slow-substeps") opt.slow_substeps = std::stoi(next());
        else if (arg == "--threads") opt.threads = std::stoi(next());
        else if (arg == "--json") opt.json = true;
    }

    std::unique_ptr<TaskPool> pool;
    if (opt.threads > 1) pool = std::make_unique<TaskPool>(unsigned(opt.threads));

    std::vector<std::string> targets;
    if (opt.scene == "all") targets = scenes::all_scene_names();
    else targets.push_back(opt.scene);

    std::vector<SceneResult> results;
    for (const auto &name : targets)
        results.push_back(run_scene(name, opt, pool.get()));

    if (opt.json) {
        std::printf("{\n  \"substeps\": %d, \"iterations\": %d, \"awake\": %s, "
                    "\"adaptive\": %s, \"analytic\": %s, \"gating\": %s, \"scenes\": [\n",
                    opt.substeps, opt.iterations, opt.awake ? "true" : "false",
                    opt.adaptive ? "true" : "false", opt.analytic ? "true" : "false",
                    opt.gating ? "true" : "false");
        for (std::size_t i = 0; i < results.size(); ++i) {
            const auto &r = results[i];
            std::printf(
                "    {\"scene\": \"%s\", \"p50_ms\": %.4f, \"p95_ms\": %.4f, \"p99_ms\": %.4f, "
                "\"max_ms\": %.4f, \"avg_ms\": %.4f, \"act_ms\": %.4f, \"sw_ms\": %.4f, "
                "\"visits\": %zu, \"drift_pct\": %.3f, \"sleep_frame\": %d, \"toi\": %zu, "
                "\"ccd_impacts\": %zu}%s\n",
                r.name.c_str(), r.p50_ms, r.p95_ms, r.p99_ms, r.max_ms, r.avg_ms,
                r.act_ms, r.sw_ms, r.contact_visits, r.height_drift_pct,
                r.first_sleep_frame, r.toi_refreshes, r.ccd_impacts,
                (i + 1 < results.size()) ? "," : "");
        }
        std::printf("  ]\n}\n");
    } else {
        std::printf("%-21s %7s %7s %7s %7s %7s %6s %6s %5s %5s %5s %6s %6s\n",
                    "Scene", "P50", "P95", "P99", "Max", "Visits", "Actms", "Swms",
                    "FastI", "SlowI", "SlpF", "TOI", "Imp");
        for (const auto &r : results) {
            const std::size_t n = std::size_t(std::max(1, opt.frames));
            std::printf("%-21s %7.4f %7.4f %7.4f %7.4f %7zu %6.3f %6.3f %5zu %5zu %5d %6zu %6zu\n",
                        r.name.c_str(), r.p50_ms, r.p95_ms, r.p99_ms, r.max_ms,
                        r.contact_visits, r.act_ms, r.sw_ms,
                        r.fast_islands / n, r.slow_islands / n, r.first_sleep_frame,
                        r.toi_refreshes, r.ccd_impacts);
        }
    }
    return 0;
}
