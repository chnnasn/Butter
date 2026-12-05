#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

struct AdaptiveIslandState {
    bool fast{true};
    std::uint32_t body_id{~0u};
    std::uint64_t generation{};
    int quiet_frames{0};
    float last_activity{0.0f};
};

void capture_prev_transforms() {
    prev_transforms_.resize(bodies_.size());
    for (std::size_t i = 0; i < bodies_.size(); ++i)
        prev_transforms_[i] = bodies_[i]->transform;
}

void move_adaptive_slot(std::size_t dst, std::size_t src) {
    move_slot(prev_transforms_, dst, src);
}

std::vector<std::uint8_t> adaptive_fast_bodies_;
std::vector<std::size_t> adaptive_due_islands_;
std::vector<std::uint32_t> adaptive_fast_slots_, adaptive_slow_slots_;

// Island-level dual-bucket adaptive substeps + motion-gated detection + analytic warm-start.
void advance_adaptive(float dt) {
    const auto &acfg = config_.adaptive;
    const int fast_sub = std::clamp(acfg.fast_substeps, 1, kMaxSubsteps);
    const int slow_sub = std::clamp(acfg.slow_substeps, 1, fast_sub);
    const float fast_h = dt / static_cast<float>(fast_sub);
    const float slow_h = dt / static_cast<float>(slow_sub);

    const auto act_start = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};

    // The build entry verifies poses and filter/material revisions. Reuse is
    // safe even when callbacks or a moving kinematic body change the contact set.
    const auto reuse_before = step_statistics_.unchanged_contact_steps;
    const bool allow_gate = acfg.motion_gated_detection && adaptive_skip_counter_ < acfg.motion_gate_max_skip_frames;
    build_contacts(fast_h, true, allow_gate);
    if (step_statistics_.unchanged_contact_steps != reuse_before) {
        ++step_statistics_.gated_narrow_skips;
        ++adaptive_skip_counter_;
    } else {
        adaptive_skip_counter_ = 0;
    }

    build_solver_islands();
    adaptive_states_.resize(solver_islands_.size());

    // Classify each island into fast vs slow bucket using kinetic activity score.
    bool any_fast = false;
    adaptive_fast_bodies_.assign(bodies_.size(), 0);
    for (std::size_t idx = 0; idx < solver_islands_.size(); ++idx) {
        auto &isl = solver_islands_[idx];
        auto &st = adaptive_states_[idx];
        const auto key = bodies_[isl.bodies.front()]->identity_slot;
        if (st.body_id != key || st.generation != identities_[key].generation) {
            st = {};
            st.body_id = key;
            st.generation = identities_[key].generation;
        }
        float max_v = 0.0f;
        for (std::uint32_t bi : isl.bodies) {
            const Body &b = *bodies_[bi];
            max_v = std::max(max_v, b.velocity.length() + b.angular_velocity.length() * 0.5f);
        }
        st.last_activity = max_v;
        step_statistics_.max_island_activity = std::max(step_statistics_.max_island_activity, max_v);

        if (static_cast<int>(isl.constraints.size()) < acfg.min_island_contacts) {
            st.fast = false;
            ++step_statistics_.slow_islands;
            continue;
        }
        if (!st.fast && max_v >= acfg.promote_score) {
            st.fast = true;
            st.quiet_frames = 0;
            ++step_statistics_.promoted_islands;
        } else if (st.fast && max_v <= acfg.demote_score) {
            if (++st.quiet_frames >= acfg.demote_quiet_frames) {
                st.fast = false;
                st.quiet_frames = 0;
                ++step_statistics_.demoted_islands;
            }
        } else if (st.fast) {
            st.quiet_frames = 0;
        }

        if (st.fast) {
            for (const auto slot : isl.bodies) adaptive_fast_bodies_[slot] = 1;
            any_fast = true;
            ++step_statistics_.fast_islands;
        } else {
            ++step_statistics_.slow_islands;
        }
    }
    adaptive_fast_slots_.clear();
    adaptive_slow_slots_.clear();
    for (std::size_t i = 0; i < bodies_.size(); ++i) {
        if (bodies_[i]->type != BodyType::Dynamic) continue;
        (adaptive_fast_bodies_[i] ? adaptive_fast_slots_ : adaptive_slow_slots_).push_back(static_cast<std::uint32_t>(i));
    }
    if (config_.detailed_profiling)
        step_statistics_.activity_ms += milliseconds(act_start);

    // Merge the two rational time grids. A bucket takes its full velocity
    // step at the start of its interval, then solves positions at its end.
    // CCD still sees both buckets at the same physical time, including movers
    // which were disconnected when the contact islands were built.
    const int vel_iters = std::max(1, config_.solver_iterations);
    const int pos_iters = resolved_position_iterations(true);
    const int relax_iters = std::max(1, config_.relaxation_iterations);
    int fast_tick = any_fast ? 0 : fast_sub;
    int slow_tick = 0;
    bool start_fast = any_fast, start_slow = true;
    int time = 0;
    const int denominator = fast_sub * slow_sub;
    while (time < denominator) {
        if (start_fast)
            for (auto i : adaptive_fast_slots_) integrate_body_velocity(*bodies_[i], fast_h);
        if (start_slow)
            for (auto i : adaptive_slow_slots_) integrate_body_velocity(*bodies_[i], slow_h);
        auto &due = adaptive_due_islands_;
        auto select = [&](bool fast, bool slow) {
            due.clear();
            for (std::size_t i = 0; i < solver_islands_.size(); ++i)
                if (adaptive_states_[i].fast ? fast : slow) due.push_back(i);
        };
        select(start_fast, start_slow);
        for (auto idx : due) {
            auto &isl = solver_islands_[idx];
            const float h = adaptive_states_[idx].fast ? fast_h : slow_h;
            refresh_contacts(isl.constraints, h);
            if (time == 0 && acfg.analytic_load_warmstart)
                apply_analytic_load_warmstart(isl.constraints, isl.bodies, h);
            if (adaptive_states_[idx].fast) ++step_statistics_.fast_island_substeps;
            else ++step_statistics_.slow_island_substeps;
        }
        auto solve_due = [&](int iterations, bool bias, bool warm) {
            if (due.empty()) return;
            const auto start = detail_clock();
            solver_bodies_.resize(bodies_.size());
            for (const auto idx : due) {
                const auto &isl = solver_islands_[idx];
                for (const auto slot : isl.bodies) pack_solver_body(slot);
                for (const auto ci : isl.constraints) {
                    const auto &c = constraints_[ci];
                    if (!bodies_[c.body_a]->is_dynamic()) pack_solver_body(c.body_a);
                    if (!bodies_[c.body_b]->is_dynamic()) pack_solver_body(c.body_b);
                }
            }
            auto solve = [&](std::size_t i) {
                const auto idx = due[i];
                solve_island_velocities(solver_islands_[idx], adaptive_states_[idx].fast ? fast_h : slow_h,
                                        iterations, bias, warm);
            };
            if (config_.parallel_for && due.size() > 1) config_.parallel_for(due.size(), solve);
            else for (std::size_t i = 0; i < due.size(); ++i) solve(i);
            for (const auto idx : due) {
                const auto &isl = solver_islands_[idx];
                step_statistics_.simd_packets += isl.packets.size();
                step_statistics_.color_builds += isl.color_builds;
                step_statistics_.color_waves += isl.packets.size();
                step_statistics_.color_build_ms += isl.color_build_ms;
            }
            step_statistics_.velocity_ms += milliseconds(start);
        };
        solve_due(vel_iters, true, true);
        const int fast_end = fast_tick < fast_sub ? (fast_tick + 1) * slow_sub : denominator + 1;
        const int slow_end = slow_tick < slow_sub ? (slow_tick + 1) * fast_sub : denominator + 1;
        const int end = std::min(fast_end, slow_end);
        const float interval = dt * (static_cast<float>(end - time) / denominator);
        start_fast = end == fast_end;
        start_slow = end == slow_end;
        if (config_.ccd.enabled) {
            advance_positions_with_ccd(interval);
        } else {
            if (start_fast)
                for (auto i : adaptive_fast_slots_) integrate_body_position(*bodies_[i], fast_h);
            if (start_slow)
                for (auto i : adaptive_slow_slots_) integrate_body_position(*bodies_[i], slow_h);
            // Shared kinematic supports must reach each bucket's end time.
            for (auto &b : bodies_)
                if (b->is_kinematic()) integrate_body_position(*b, interval);
        }
        select(start_fast, start_slow);
        if (config_.contact_hertz > 0)
            solve_due(relax_iters, false, false);
        else if (pos_iters > 0)
            for (const auto idx : due) {
                auto &isl = solver_islands_[idx];
                solve_positions_subset(isl.constraints, isl.joints, pos_iters);
            }
        if (start_fast) ++fast_tick;
        if (start_slow) ++slow_tick;
        time = end;
    }
}

#endif
