#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace butter::core {

struct ProfileFrame {
    double total_ms{0.0};
    double integrate_ms{0.0};
    double broadphase_ms{0.0};
    double narrowphase_ms{0.0};
    double ccd_ms{0.0};
    double velocity_solve_ms{0.0};
    double position_solve_ms{0.0};
    double sleep_ms{0.0};
    std::size_t candidate_pairs{0};
    std::size_t active_contacts{0};
    std::size_t awake_bodies{0};
    std::size_t solver_islands{0};
    std::size_t simd_packets{0};
    std::size_t warm_started_points{0};
    std::size_t cache_hits{0};
    std::size_t cache_total{0};
    std::size_t allocations{0};

    double cache_hit_rate() const noexcept {
        return cache_total > 0 ? static_cast<double>(cache_hits) / static_cast<double>(cache_total) : 0.0;
    }
};

struct ProfileSummary {
    std::size_t frames{0};
    double mean_ms{0.0};
    double p50_ms{0.0};
    double p95_ms{0.0};
    double p99_ms{0.0};
    double max_ms{0.0};
    double avg_broadphase_ms{0.0};
    double avg_narrowphase_ms{0.0};
    double avg_velocity_ms{0.0};
    double avg_position_ms{0.0};
    double avg_ccd_ms{0.0};
};

// Lightweight opt-in physics profiler capturing per-step breakdowns from any 2D or 3D World.
class PhysicsProfiler {
  public:
    explicit PhysicsProfiler(bool enabled = false, std::size_t history_limit = 1024)
        : enabled_(enabled), history_limit_(std::max<std::size_t>(1, history_limit)) {}

    bool enabled() const noexcept { return enabled_; }
    void set_enabled(bool value) noexcept { enabled_ = value; }
    void clear() { history_.clear(); }
    const std::vector<ProfileFrame> &history() const noexcept { return history_; }

    template <typename WorldT>
    void record_step(const WorldT &world, double total_ms, std::size_t allocations = 0) {
        if (!enabled_)
            return;
        const auto &s = world.step_statistics();
        ProfileFrame f{};
        f.total_ms = total_ms;
        f.broadphase_ms = s.broadphase_ms;
        f.narrowphase_ms = s.narrow_ms > 0.0 ? s.narrow_ms : s.detection_ms;
        f.ccd_ms = s.ccd_ms;
        f.velocity_solve_ms = s.velocity_ms;
        f.position_solve_ms = s.position_ms;
        f.sleep_ms = s.sleeping_ms;
        f.candidate_pairs = s.candidate_pairs;
        f.active_contacts = s.active_constraints;
        f.awake_bodies = s.awake_bodies;
        f.solver_islands = s.solver_islands;
        f.simd_packets = s.simd_packets;
        f.warm_started_points = s.warm_started_points;
        f.cache_hits = s.reused_manifolds;
        f.cache_total = s.reused_manifolds + s.narrow_tests;
        f.allocations = allocations;
        if (history_.size() >= history_limit_)
            history_.erase(history_.begin());
        history_.push_back(f);
    }

    template <typename WorldT>
    void step_and_record(WorldT &world, float dt) {
        if (!enabled_) {
            world.step(dt);
            return;
        }
        const auto t0 = std::chrono::steady_clock::now();
        world.step(dt);
        const double ms = std::chrono::duration<double, std::milli>(
                              std::chrono::steady_clock::now() - t0)
                              .count();
        record_step(world, ms);
    }

    ProfileSummary summarize() const {
        ProfileSummary out{};
        if (history_.empty())
            return out;
        out.frames = history_.size();
        std::vector<double> times;
        times.reserve(history_.size());
        for (const auto &f : history_) {
            times.push_back(f.total_ms);
            out.mean_ms += f.total_ms;
            out.avg_broadphase_ms += f.broadphase_ms;
            out.avg_narrowphase_ms += f.narrowphase_ms;
            out.avg_velocity_ms += f.velocity_solve_ms;
            out.avg_position_ms += f.position_solve_ms;
            out.avg_ccd_ms += f.ccd_ms;
        }
        const double inv = 1.0 / static_cast<double>(history_.size());
        out.mean_ms *= inv;
        out.avg_broadphase_ms *= inv;
        out.avg_narrowphase_ms *= inv;
        out.avg_velocity_ms *= inv;
        out.avg_position_ms *= inv;
        out.avg_ccd_ms *= inv;
        std::sort(times.begin(), times.end());
        auto pct = [&](double q) {
            const std::size_t idx = std::min(
                times.size() - 1,
                static_cast<std::size_t>(std::ceil(q * static_cast<double>(times.size()))) - 1);
            return times[idx];
        };
        out.p50_ms = pct(0.50);
        out.p95_ms = pct(0.95);
        out.p99_ms = pct(0.99);
        out.max_ms = times.back();
        return out;
    }

  private:
    bool enabled_{false};
    std::size_t history_limit_{1024};
    std::vector<ProfileFrame> history_;
};

} // namespace butter::core
