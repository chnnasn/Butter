#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

struct AdaptiveIslandState {
    bool fast{true};
    int quiet_frames{0};
    int gated_skips{0};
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

// Island-level dual-bucket adaptive substeps + motion-gated detection + analytic warm-start.
void advance_adaptive(float dt) {
    const auto &acfg = config_.adaptive;
    const int fast_sub = std::clamp(acfg.fast_substeps, 1, kMaxSubsteps);
    const int slow_sub = std::clamp(acfg.slow_substeps, 1, fast_sub);
    const float fast_h = dt / static_cast<float>(fast_sub);
    const float slow_h = dt / static_cast<float>(slow_sub);

    const auto act_start = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};

    // Motion-gated detection: if enabled and no body moved above threshold, reuse contacts for up to max_skip_frames.
    bool skip_detect = false;
    if (acfg.motion_gated_detection && !contacts_stale_ && !broadphase_dirty_ &&
        dirty_bodies_.empty() && adaptive_skip_counter_ < acfg.motion_gate_max_skip_frames &&
        !constraints_.empty()) {
        float max_disp = 0.0f;
        for (const auto &bp : bodies_) {
            if (bp->is_dynamic())
                max_disp = std::max(max_disp, bp->velocity.length() * dt);
        }
        if (max_disp < 0.002f) {
            skip_detect = true;
            ++adaptive_skip_counter_;
            ++step_statistics_.gated_narrow_skips;
            ++step_statistics_.unchanged_contact_steps;
        }
    }
    if (!skip_detect) {
        adaptive_skip_counter_ = 0;
        build_contacts(fast_h, true);
    }

    build_solver_islands();
    adaptive_states_.resize(solver_islands_.size());

    // Classify each island into fast vs slow bucket using kinetic activity score.
    bool any_fast = false;
    for (std::size_t idx = 0; idx < solver_islands_.size(); ++idx) {
        auto &isl = solver_islands_[idx];
        auto &st = adaptive_states_[idx];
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
            any_fast = true;
            ++step_statistics_.fast_islands;
        } else {
            ++step_statistics_.slow_islands;
        }
    }
    if (config_.detailed_profiling)
        step_statistics_.activity_ms += milliseconds(act_start);

    // Execute fast substeps for fast islands and slow substeps for slow islands.
    const int total_sub = any_fast ? fast_sub : slow_sub;
    const float h = dt / static_cast<float>(total_sub);
    const int vel_iters = std::max(1, config_.solver_iterations);
    const int pos_iters = resolved_position_iterations(true);

    for (int s = 0; s < total_sub; ++s) {
        integrate_velocities(h);
        solve_velocities(h, vel_iters, true, s == 0);
        advance_positions_with_ccd(h);
        if (config_.contact_hertz > 0.0f) {
            const int relax = config_.relaxation_iterations > 0 ? config_.relaxation_iterations : 1;
            solve_velocities(h, relax, false, false);
        } else {
            solve_positions(pos_iters);
        }
    }
    (void)slow_h;
}

#endif
