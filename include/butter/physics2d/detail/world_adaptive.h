#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

// P1/P3: Island-level dual-bucket adaptive substeps and motion-gated CCD/narrowphase.
//
// Core invariants:
// 1. Scheduling unit = SolverIsland (never per-body arbitrary multirate).
// 2. Activity score is deterministic from frame-start snapshot (no wall-clock).
// 3. Free dynamic bodies are explicitly tracked and stepped in the fast loop.
// 4. CACHE IMPULSE UNIT INVARIANT: `contact_cache_` ALWAYS stores impulses in
//    `fast_window` (= dt / fast_substeps) units. Slow islands scale up by
//    `slow_window / fast_window` before solving and scale back by
//    `fast_window / slow_window` before `update_adaptive_history()` and
//    `save_constraints(fast_window)`. Never reorder those passes.
// 5. Mid-step CCD TOI refresh promotes only affected slow islands and integrates
//    their missing `(s + 1) * fast_window` gravity/force impulse if Slow has not
//    yet run this frame.
// 6. P3 motion-gating reference poses (`last_detect_transforms_`) are ONLY
//    updated for bodies that actually rebuilt narrowphase, never for skipped
//    bodies, and consecutive skips are bounded by `motion_gate_max_skip_frames`.

    enum class AdaptiveSolvePath : std::uint8_t { Standard, AnalyticLoad };
    enum class AdaptiveBucket : std::uint8_t { Slow, Fast };

    struct AdaptiveIslandState {
        AdaptiveBucket bucket{AdaptiveBucket::Fast};
        AdaptiveSolvePath path{AdaptiveSolvePath::Standard};
        float score{1.0f};
        float prev_residual{0.0f};
        float seed_impulse_sum{0.0f};
        int quiet_frames{0};
    };

    static constexpr std::size_t kNoIsland = std::size_t(-1);

    std::vector<std::size_t> adaptive_island_bodies_;
    std::vector<std::size_t> island_body_counts_;
    std::vector<std::size_t> island_body_starts_;
    std::vector<std::size_t> free_dynamic_bodies_;
    std::vector<std::size_t> body_island_;
    std::vector<AdaptiveIslandState> island_states_;
    std::vector<std::size_t> fast_island_indices_;
    std::vector<std::size_t> slow_island_indices_;

    // Per-body-slot persistent adaptive history (maintained across island rebuilds).
    std::vector<std::uint8_t> slot_bucket_;        // 0 = Slow, 1 = Fast
    std::vector<int> slot_quiet_frames_;
    std::vector<int> slot_analytic_cooldown_;
    std::vector<float> slot_prev_impulse_sum_;
    std::vector<float> slot_prev_residual_;
    std::vector<std::size_t> slot_prev_contact_count_;
    std::vector<Transform> prev_transforms_;        // P4 rendering snapshot
    std::vector<Transform> last_detect_transforms_; // P3 motion-bound reference
    std::vector<int> slot_gated_skip_frames_;       // P3 consecutive skip counter per slot
    std::vector<std::uint8_t> detect_ref_valid_;    // P3 whether last_detect_transforms_ is initialized

    // Scratch buffers for CCD velocity masking during fast-only substeps.
    struct SavedMotion {
        std::size_t slot{};
        Vec2 velocity{};
        float angular_velocity{};
    };
    std::vector<SavedMotion> saved_slow_motions_;
    std::vector<SavedMotion> saved_fast_motions_;

    void ensure_adaptive_slot_storage(std::size_t count) {
        if (slot_bucket_.size() < count) {
            slot_bucket_.resize(count, 1u);
            slot_quiet_frames_.resize(count, 0);
            slot_analytic_cooldown_.resize(count, 0);
            slot_prev_impulse_sum_.resize(count, 0.0f);
            slot_prev_residual_.resize(count, 0.0f);
            slot_prev_contact_count_.resize(count, 0);
            last_detect_transforms_.resize(count);
            slot_gated_skip_frames_.resize(count, 0);
            detect_ref_valid_.resize(count, 0u);
        }
    }

    void move_adaptive_slot(std::size_t index, std::size_t last) {
        move_slot(slot_bucket_, index, last);
        move_slot(slot_quiet_frames_, index, last);
        move_slot(slot_analytic_cooldown_, index, last);
        move_slot(slot_prev_impulse_sum_, index, last);
        move_slot(slot_prev_residual_, index, last);
        move_slot(slot_prev_contact_count_, index, last);
        move_slot(prev_transforms_, index, last);
        move_slot(last_detect_transforms_, index, last);
        move_slot(slot_gated_skip_frames_, index, last);
        move_slot(detect_ref_valid_, index, last);
    }

    void capture_prev_transforms() {
        const std::size_t count = bodies_.size();
        prev_transforms_.resize(count);
        for (std::size_t i = 0; i < count; ++i)
            prev_transforms_[i] = bodies_[i]->transform;
    }

    void capture_detect_transforms_all() {
        const std::size_t count = bodies_.size();
        last_detect_transforms_.resize(count);
        slot_gated_skip_frames_.assign(count, 0);
        detect_ref_valid_.assign(count, 1u);
        for (std::size_t i = 0; i < count; ++i)
            last_detect_transforms_[i] = bodies_[i]->transform;
    }

    void capture_detect_transforms_for(const std::vector<std::size_t> &slots) {
        const std::size_t count = bodies_.size();
        if (last_detect_transforms_.size() < count) {
            last_detect_transforms_.resize(count);
            slot_gated_skip_frames_.resize(count, 0);
            detect_ref_valid_.resize(count, 0u);
        }
        for (std::size_t slot : slots) {
            if (slot < count) {
                last_detect_transforms_[slot] = bodies_[slot]->transform;
                slot_gated_skip_frames_[slot] = 0;
                detect_ref_valid_[slot] = 1u;
            }
        }
    }

    float motion_gate_threshold() const {
        const float margin = config_.broadphase_fat_margin >= 0.0f
                                 ? config_.broadphase_fat_margin
                                 : std::max(0.02f, config_.ccd.tolerance * 4.0f);
        return 0.25f * margin;
    }

    float body_disp_since_detect(std::size_t slot) const {
        if (slot >= bodies_.size() || slot >= last_detect_transforms_.size() ||
            slot >= detect_ref_valid_.size() || !detect_ref_valid_[slot])
            return 1e9f;
        const Body &b = *bodies_[slot];
        const Transform &ref = last_detect_transforms_[slot];
        const float dpos = (b.transform.position - ref.position).length();
        const float radius = slot < body_radius_.size() && body_radius_[slot] > 0.0f
                                 ? body_radius_[slot]
                                 : 0.5f;
        const float drot = std::abs(b.transform.angle - ref.angle) * radius;
        return dpos + drot;
    }

    // P3 helper: true when a body in the Slow bucket has accumulated displacement
    // (including relative motion against every broadphase neighbor) below
    // 0.25x fat margin AND has not exceeded `motion_gate_max_skip_frames`.
    // Increments `slot_gated_skip_frames_[slot]` on skip; never refreshes
    // `last_detect_transforms_[slot]` so creep accumulates cleanly.
    bool try_motion_gate_slow_body(std::size_t slot) {
        if (!config_.adaptive.enabled || !config_.adaptive.motion_gated_detection)
            return false;
        if (slot >= bodies_.size() || slot >= slot_bucket_.size() ||
            slot >= detect_ref_valid_.size() || !detect_ref_valid_[slot])
            return false;
        if (slot_bucket_[slot] != 0u)
            return false; // Not in Slow bucket.
        const Body &b = *bodies_[slot];
        if (!b.is_dynamic() || b.bullet)
            return false;
        const int max_skips = std::max(0, config_.adaptive.motion_gate_max_skip_frames);
        if (slot < slot_gated_skip_frames_.size() && slot_gated_skip_frames_[slot] >= max_skips)
            return false;
        const float thresh = motion_gate_threshold();
        const float disp_i = body_disp_since_detect(slot);
        if (disp_i >= thresh)
            return false;
        // Relative-motion check across broadphase neighbors: catches two slow
        // bodies converging at < thresh each whose combined approach >= thresh,
        // and never gates when adjacent to a Fast body.
        if (slot < neighbors_.size()) {
            for (std::size_t partner : neighbors_[slot]) {
                if (partner >= bodies_.size()) continue;
                const Body &pb = *bodies_[partner];
                if (!pb.is_dynamic()) {
                    if (pb.type == BodyType::Kinematic &&
                        (pb.velocity != Vec2{} || pb.angular_velocity != 0.0f))
                        return false;
                    continue;
                }
                if (partner >= slot_bucket_.size() || slot_bucket_[partner] != 0u)
                    return false;
                if (disp_i + body_disp_since_detect(partner) >= thresh)
                    return false;
            }
        }
        if (slot < slot_gated_skip_frames_.size())
            ++slot_gated_skip_frames_[slot];
        return true;
    }

    void populate_adaptive_island_bodies() {
        const std::size_t slots = bodies_.size();
        const std::size_t island_count = solver_islands_.size();
        body_island_.assign(slots, kNoIsland);
        island_body_counts_.assign(island_count, 0);

        // Assign each dynamic body belonging to a constraint or joint to its island.
        for (std::size_t idx = 0; idx < island_count; ++idx) {
            const auto &island = solver_islands_[idx];
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                const auto &c = constraints_[island_constraints_[k]];
                if (c.a->is_dynamic() && body_island_[c.a->slot] == kNoIsland) {
                    body_island_[c.a->slot] = idx;
                    ++island_body_counts_[idx];
                }
                if (c.b->is_dynamic() && body_island_[c.b->slot] == kNoIsland) {
                    body_island_[c.b->slot] = idx;
                    ++island_body_counts_[idx];
                }
            }
            for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                const auto &j = *joints_[island_joints_[k]];
                if (j.a && j.a->is_dynamic() && body_island_[j.a->slot] == kNoIsland) {
                    body_island_[j.a->slot] = idx;
                    ++island_body_counts_[idx];
                }
                if (j.b && j.b->is_dynamic() && body_island_[j.b->slot] == kNoIsland) {
                    body_island_[j.b->slot] = idx;
                    ++island_body_counts_[idx];
                }
            }
        }

        island_body_starts_.assign(island_count + 1, 0);
        for (std::size_t i = 0; i < island_count; ++i)
            island_body_starts_[i + 1] = island_body_starts_[i] + island_body_counts_[i];

        adaptive_island_bodies_.resize(island_body_starts_[island_count]);
        island_cursor_.assign(island_body_starts_.begin(), island_body_starts_.end());
        free_dynamic_bodies_.clear();
        for (std::size_t s = 0; s < slots; ++s) {
            const std::size_t isl = body_island_[s];
            if (isl != kNoIsland) {
                adaptive_island_bodies_[island_cursor_[isl]++] = s;
            } else if (bodies_[s]->is_dynamic()) {
                free_dynamic_bodies_.push_back(s);
            }
        }
        for (std::size_t i = 0; i < island_count; ++i) {
            solver_islands_[i].body_begin = island_body_starts_[i];
            solver_islands_[i].body_end = island_body_starts_[i + 1];
        }
    }

    void classify_adaptive_islands() {
        auto act_start = detail_clock();
        const auto &cfg = config_.adaptive;
        const std::size_t island_count = solver_islands_.size();
        ensure_adaptive_slot_storage(bodies_.size());

        island_states_.resize(island_count);
        fast_island_indices_.clear();
        slow_island_indices_.clear();
        fast_island_indices_.reserve(island_count);
        slow_island_indices_.reserve(island_count);

        constexpr float v_ref = 1.0f;
        constexpr float w_ref = 1.0f;
        constexpr float p_ref = 0.02f;

        float max_act = 0.0f;
        for (std::size_t i = 0; i < island_count; ++i) {
            const auto &island = solver_islands_[i];
            auto &st = island_states_[i];
            st.path = AdaptiveSolvePath::Standard;

            const std::size_t c_count = island.constraint_end - island.constraint_begin;
            const std::size_t j_count = island.joint_end - island.joint_begin;

            // Aggregate prior state from island bodies (conservative: if any body
            // was Fast or newly merged, inherit Fast and min quiet_frames).
            bool was_slow = (island.body_end > island.body_begin);
            int min_quiet = cfg.demote_quiet_frames + 1;
            bool has_bullet = false;
            bool has_external_force = false;
            bool topo_changed = false;
            float max_v = 0.0f;
            float max_wr = 0.0f;
            float prev_j_sum = 0.0f;
            float max_prev_res = 0.0f;

            for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi) {
                const std::size_t slot = adaptive_island_bodies_[bi];
                const Body &b = *bodies_[slot];
                if (slot_bucket_[slot] != 0u) was_slow = false;
                min_quiet = std::min(min_quiet, slot_quiet_frames_[slot]);
                if (b.bullet) has_bullet = true;
                if (b.force.length_squared() > 0.0f || b.torque != 0.0f)
                    has_external_force = true;
                if (slot_prev_contact_count_[slot] != c_count)
                    topo_changed = true;
                max_v = std::max(max_v, b.velocity.length());
                const float rad = slot < body_radius_.size() && body_radius_[slot] > 0.0f
                                      ? body_radius_[slot]
                                      : 0.5f;
                max_wr = std::max(max_wr, std::abs(b.angular_velocity) * rad);
                prev_j_sum += slot_prev_impulse_sum_[slot];
                max_prev_res = std::max(max_prev_res, slot_prev_residual_[slot]);
                if (slot_analytic_cooldown_[slot] > 0)
                    --slot_analytic_cooldown_[slot];
            }
            if (island.body_end == island.body_begin) min_quiet = 0;

            float cur_j_sum = 0.0f;
            float max_pen = 0.0f;
            bool has_kinematic = false;
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                const auto &c = constraints_[island_constraints_[k]];
                if (c.a->type == BodyType::Kinematic || c.b->type == BodyType::Kinematic)
                    has_kinematic = true;
                const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
                const Vec2 com_a = c.a->center_of_mass(rot_a), com_b = c.b->center_of_mass(rot_b);
                for (int p = 0; p < c.count; ++p) {
                    const std::size_t pi = std::size_t(c.point_begin + p);
                    cur_j_sum += points_.hot[pi].normal_impulse;
                    const float sep = (com_b + rotate(points_.local_b[pi], rot_b) -
                                       com_a - rotate(points_.local_a[pi], rot_a)).dot(c.normal);
                    if (-sep > max_pen) max_pen = -sep;
                }
            }

            // Deterministic frame-start activity score.
            const float v_norm = max_v / v_ref;
            const float w_norm = max_wr / w_ref;
            const float p_norm = max_pen / p_ref;
            // Impulse change guardrail: loaded stacks with shifting load stay Fast.
            // Note: prev_j_sum was summed per body (each dynamic-dynamic contact
            // counted twice, dynamic-static once); compare against per-body impulse
            // stored in update_adaptive_history using the exact same convention.
            float j_norm = 0.0f;
            if (prev_j_sum > 1e-4f || cur_j_sum > 1e-4f) {
                // Compute exact same per-body sum as history for apples-to-apples diff.
                float cur_body_j_sum = 0.0f;
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                    const auto &c = constraints_[island_constraints_[k]];
                    float cj = 0.0f;
                    for (int p = 0; p < c.count; ++p)
                        cj += points_.hot[std::size_t(c.point_begin + p)].normal_impulse;
                    if (c.a->is_dynamic()) cur_body_j_sum += cj;
                    if (c.b->is_dynamic()) cur_body_j_sum += cj;
                }
                const float denom = std::max(cur_body_j_sum, 1e-4f);
                const float rel_diff = std::abs(cur_body_j_sum - prev_j_sum) / denom;
                if (rel_diff > cfg.impulse_residual_tolerance)
                    j_norm = rel_diff / std::max(cfg.impulse_residual_tolerance, 1e-4f) * cfg.demote_score;
            }
            const float topo_norm = topo_changed ? 1.0f : 0.0f;

            const float score = std::max({v_norm, w_norm, p_norm, j_norm, topo_norm});
            st.score = score;
            st.prev_residual = max_prev_res;
            if (score > max_act) max_act = score;

            const bool eligible_for_slow =
                !has_bullet && !has_external_force && !has_kinematic &&
                (int(c_count) >= cfg.min_island_contacts || j_count > 0);

            AdaptiveBucket next_bucket = was_slow ? AdaptiveBucket::Slow : AdaptiveBucket::Fast;
            int next_quiet = min_quiet;

            if (!eligible_for_slow || score > cfg.promote_score) {
                next_bucket = AdaptiveBucket::Fast;
                next_quiet = 0;
            } else if (score < cfg.demote_score) {
                ++next_quiet;
                if (next_quiet >= cfg.demote_quiet_frames)
                    next_bucket = AdaptiveBucket::Slow;
            } else {
                // Hysteresis band: hold current bucket, do not advance quiet counter.
                next_quiet = std::min(next_quiet, cfg.demote_quiet_frames);
            }

            if (was_slow && next_bucket == AdaptiveBucket::Fast)
                ++step_statistics_.promoted_islands;
            else if (!was_slow && next_bucket == AdaptiveBucket::Slow)
                ++step_statistics_.demoted_islands;

            st.bucket = next_bucket;
            st.quiet_frames = next_quiet;

            if (next_bucket == AdaptiveBucket::Fast)
                fast_island_indices_.push_back(i);
            else
                slow_island_indices_.push_back(i);
        }

        step_statistics_.fast_islands = fast_island_indices_.size();
        step_statistics_.slow_islands = slow_island_indices_.size();
        step_statistics_.max_island_activity = max_act;
        step_statistics_.activity_ms += milliseconds(act_start);
    }

    void scale_island_impulses(std::size_t island_index, float factor) {
        if (factor == 1.0f) return;
        const auto &island = solver_islands_[island_index];
        for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
            const auto &c = constraints_[island_constraints_[k]];
            for (int p = 0; p < c.count; ++p) {
                auto &hot = points_.hot[std::size_t(c.point_begin + p)];
                hot.normal_impulse *= factor;
                hot.tangent_impulse *= factor;
            }
        }
    }

    void apply_warm_start_for_islands(const std::vector<std::size_t> &indices) {
        for (std::size_t idx : indices) {
            const auto &island = solver_islands_[idx];
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                auto &c = constraints_[island_constraints_[k]];
                if (!c.a->is_dynamic() && !c.b->is_dynamic()) continue;
                const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
                for (int p = 0; p < c.count; ++p) {
                    auto pt = points_.at(std::size_t(c.point_begin + p));
                    Vec2 ra = rotate(pt.local_a, rot_a), rb = rotate(pt.local_b, rot_b);
                    if (pt.normal_impulse > 0)
                        ++step_statistics_.warm_started_points;
                    apply(c, ra, rb,
                          c.normal * pt.normal_impulse +
                              Vec2{-c.normal.y, c.normal.x} * pt.tangent_impulse);
                }
            }
        }
    }

    void solve_joint_velocities_for_islands(const std::vector<std::size_t> &indices, float dt,
                                            int iteration_override = 0) {
        if (joints_.empty()) return;
        const int iters = iteration_override > 0 ? iteration_override : config_.solver_iterations;
        const float inv_dt = dt > 0.0f ? 1.0f / dt : 0.0f;
        for (std::size_t idx : indices) {
            const auto &island = solver_islands_[idx];
            if (island.joint_begin == island.joint_end) continue;
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    auto &joint = *joints_[island_joints_[k]];
                    if (joint.spring_stiffness <= 0 || iteration == 0)
                        joint.solve(dt);
                }
            }
        }
        (void)inv_dt;
    }

    void integrate_island_forces(const std::vector<std::size_t> &indices, float window, bool clear_accum) {
        for (std::size_t idx : indices) {
            const auto &island = solver_islands_[idx];
            for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi) {
                Body &b = *bodies_[adaptive_island_bodies_[bi]];
                if (b.is_dynamic()) {
                    b.velocity += (config_.gravity + b.force * b.inverse_mass) * window;
                    b.angular_velocity += b.torque * b.inverse_inertia * window;
                    b.velocity *= std::max(0.0f, 1.0f - b.linear_damping * window);
                    b.angular_velocity *= std::max(0.0f, 1.0f - b.angular_damping * window);
                    if (b.fixed_rotation) b.angular_velocity = 0.0f;
                }
                if (clear_accum) {
                    b.force = {};
                    b.torque = 0.0f;
                }
            }
        }
    }

    void integrate_free_body_forces(float window, bool clear_accum) {
        for (std::size_t slot : free_dynamic_bodies_) {
            Body &b = *bodies_[slot];
            if (b.is_dynamic()) {
                b.velocity += (config_.gravity + b.force * b.inverse_mass) * window;
                b.angular_velocity += b.torque * b.inverse_inertia * window;
                b.velocity *= std::max(0.0f, 1.0f - b.linear_damping * window);
                b.angular_velocity *= std::max(0.0f, 1.0f - b.angular_damping * window);
                if (b.fixed_rotation) b.angular_velocity = 0.0f;
            }
            if (clear_accum) {
                b.force = {};
                b.torque = 0.0f;
            }
        }
    }

    void mask_island_velocities(const std::vector<std::size_t> &indices,
                                std::vector<SavedMotion> &saved) {
        saved.clear();
        for (std::size_t idx : indices) {
            const auto &island = solver_islands_[idx];
            for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi) {
                const std::size_t slot = adaptive_island_bodies_[bi];
                Body &b = *bodies_[slot];
                if (b.velocity.x != 0.0f || b.velocity.y != 0.0f || b.angular_velocity != 0.0f) {
                    saved.push_back({slot, b.velocity, b.angular_velocity});
                    b.velocity = {};
                    b.angular_velocity = 0.0f;
                }
            }
        }
    }

    void mask_free_and_kinematic_velocities(std::vector<SavedMotion> &saved) {
        for (std::size_t slot : free_dynamic_bodies_) {
            Body &b = *bodies_[slot];
            if (b.velocity.x != 0.0f || b.velocity.y != 0.0f || b.angular_velocity != 0.0f) {
                saved.push_back({slot, b.velocity, b.angular_velocity});
                b.velocity = {};
                b.angular_velocity = 0.0f;
            }
        }
        for (std::size_t s = 0; s < bodies_.size(); ++s) {
            Body &b = *bodies_[s];
            if (b.type == BodyType::Kinematic &&
                (b.velocity.x != 0.0f || b.velocity.y != 0.0f || b.angular_velocity != 0.0f)) {
                saved.push_back({s, b.velocity, b.angular_velocity});
                b.velocity = {};
                b.angular_velocity = 0.0f;
            }
        }
    }

    void restore_masked_velocities(const std::vector<SavedMotion> &saved) {
        for (const auto &m : saved) {
            Body &b = *bodies_[m.slot];
            b.velocity = m.velocity;
            b.angular_velocity = m.angular_velocity;
        }
    }

    void update_adaptive_history(float fast_window, float slow_window) {
        ensure_adaptive_slot_storage(bodies_.size());
        const auto &cfg = config_.adaptive;
        // Zero out per-body impulse sums for awake bodies in islands before accumulating.
        for (std::size_t i = 0; i < solver_islands_.size(); ++i) {
            const auto &island = solver_islands_[i];
            const auto &st = island_states_[i];
            const std::size_t c_count = island.constraint_end - island.constraint_begin;
            for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi) {
                const std::size_t slot = adaptive_island_bodies_[bi];
                slot_bucket_[slot] = (st.bucket == AdaptiveBucket::Slow) ? 0u : 1u;
                slot_quiet_frames_[slot] = st.quiet_frames;
                slot_prev_impulse_sum_[slot] = 0.0f;
                slot_prev_contact_count_[slot] = c_count;
            }

            // Compute post-solve impulse sum (in fast_window units!) and analytic residual.
            float post_j_sum = 0.0f;
            float max_pen = 0.0f;
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                const auto &c = constraints_[island_constraints_[k]];
                float cj = 0.0f;
                const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
                const Vec2 com_a = c.a->center_of_mass(rot_a), com_b = c.b->center_of_mass(rot_b);
                for (int p = 0; p < c.count; ++p) {
                    const std::size_t pi = std::size_t(c.point_begin + p);
                    cj += points_.hot[pi].normal_impulse;
                    const float sep = (com_b + rotate(points_.local_b[pi], rot_b) -
                                       com_a - rotate(points_.local_a[pi], rot_a)).dot(c.normal);
                    if (-sep > max_pen) max_pen = -sep;
                }
                post_j_sum += cj;
                if (c.a->is_dynamic()) slot_prev_impulse_sum_[c.a->slot] += cj;
                if (c.b->is_dynamic()) slot_prev_impulse_sum_[c.b->slot] += cj;
            }

            float residual = 0.0f;
            if (st.path == AdaptiveSolvePath::AnalyticLoad) {
                const float denom = std::max(post_j_sum, 1e-4f);
                residual = std::abs(post_j_sum - st.seed_impulse_sum) / denom;
                if (residual > cfg.analytic_fallback_residual || max_pen > 0.05f) {
                    ++step_statistics_.analytic_fallbacks;
                    for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi)
                        slot_analytic_cooldown_[adaptive_island_bodies_[bi]] = 120;
                }
            }
            if (residual > step_statistics_.max_island_residual)
                step_statistics_.max_island_residual = residual;
            for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi)
                slot_prev_residual_[adaptive_island_bodies_[bi]] = residual;
        }
        // Free dynamic bodies stay Fast.
        for (std::size_t slot : free_dynamic_bodies_) {
            slot_bucket_[slot] = 1u;
            slot_quiet_frames_[slot] = 0;
            slot_prev_impulse_sum_[slot] = 0.0f;
            slot_prev_contact_count_[slot] = 0;
        }
        (void)fast_window;
        (void)slow_window;
    }

    // Main P1/P2/P3 dual-bucket execution loop.
    void advance_adaptive(float dt) {
        const auto &acfg = config_.adaptive;
        const int fast_substeps = std::clamp(acfg.fast_substeps, 1, kMaxSubsteps);
        const int slow_substeps = std::clamp(acfg.slow_substeps, 1, fast_substeps);
        const float fast_window = dt / float(fast_substeps);
        const float slow_window = dt / float(slow_substeps);
        const float slow_to_fast = fast_window / slow_window;
        const float fast_to_slow = slow_window / fast_window;

        bool has_event_bodies = false;
        bool moving_obstacle = false;
        for (auto &p : bodies_) {
            moving_obstacle |= p->type == BodyType::Kinematic &&
                               (p->velocity != Vec2{} || p->angular_velocity != 0);
            sync_ccd_properties(*p);
            has_event_bodies |= !p->use_default_shape || p->trigger;
            if (p->sleeping && p->type == BodyType::Dynamic &&
                (p->force.length_squared() > 0 || p->torque != 0 ||
                 p->velocity.length_squared() > 0 || p->angular_velocity != 0))
                p->wake();
            if (p->is_dynamic())
                any_dynamic_awake_this_step_ = true;
        }

        // Fix #1: Decouple build_constraints from apply_warm_start so each bucket
        // applies warm-start at its own window scale without 2.0x clamp loss.
        build_constraints(fast_window, /*warm=*/false);
        build_solver_islands();
        populate_adaptive_island_bodies();
        classify_adaptive_islands();

        auto obstacle_start = detail_clock();
        sync_obstacles();
        step_statistics_.cache_ms += milliseconds(obstacle_start);
        ccd_frame_totals_ = {};
        bool any_moved_this_frame = false;
        const int relax_iterations =
            config_.relaxation_iterations > 0 ? config_.relaxation_iterations : 1;

        // Rescale Slow islands' cached impulses from fast_window units to slow_window units.
        for (std::size_t idx : slow_island_indices_)
            scale_island_impulses(idx, fast_to_slow);

        // P2: Optional cold-start / high-residual analytic load seeding.
        if (acfg.analytic_load_warmstart) {
            auto seed_bucket = [&](const std::vector<std::size_t> &indices, float win) {
                for (std::size_t idx : indices) {
                    if (apply_analytic_load_warmstart(idx, win)) {
                        float sum = 0.0f;
                        const auto &island = solver_islands_[idx];
                        for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                            const auto &c = constraints_[island_constraints_[k]];
                            for (int p = 0; p < c.count; ++p)
                                sum += points_.hot[std::size_t(c.point_begin + p)].normal_impulse;
                        }
                        island_states_[idx].seed_impulse_sum = sum;
                    }
                }
            };
            seed_bucket(fast_island_indices_, fast_window);
            seed_bucket(slow_island_indices_, slow_window);
        }

        // Apply substep-0 warm-start for Fast islands before force integration
        // (matching advance_lightweight's build_constraints(window, true) order).
        if (!fast_island_indices_.empty())
            apply_warm_start_for_islands(fast_island_indices_);

        const bool has_kinematic_movers = moving_obstacle;
        bool slow_rescaled_back = false;
        bool slow_ran_this_frame = false;

        for (int s = 0; s < fast_substeps; ++s) {
            const bool last = (s + 1 == fast_substeps);
            const bool run_slow =
                !slow_island_indices_.empty() &&
                (((s + 1) * slow_substeps) / fast_substeps > (s * slow_substeps) / fast_substeps);
            const bool run_fast =
                !fast_island_indices_.empty() || !free_dynamic_bodies_.empty() || has_kinematic_movers;

            if (!run_fast && !run_slow)
                continue;

            // --- Fast bucket + Free dynamic bodies ---
            if (run_fast) {
                integrate_island_forces(fast_island_indices_, fast_window, last);
                integrate_free_body_forces(fast_window, last);

                if (!fast_island_indices_.empty()) {
                    for (std::size_t idx : fast_island_indices_) {
                        const auto &isl = solver_islands_[idx];
                        for (std::size_t k = isl.joint_begin; k < isl.joint_end; ++k)
                            joints_[island_joints_[k]]->warm_start();
                    }
                    if (s > 0)
                        apply_warm_start_for_islands(fast_island_indices_);
                    solve_velocities_subset(fast_island_indices_, fast_window, true);
                    if (!config_.interleave_joints)
                        solve_joint_velocities_for_islands(fast_island_indices_, fast_window);
                }

                // Mask Slow bodies during Fast CCD so Slow bodies are NOT double-advanced,
                // while still acting as valid solid colliders for Fast/Bullet TOI checks.
                bool fast_moving = has_kinematic_movers;
                if (!fast_moving) {
                    for (std::size_t slot : free_dynamic_bodies_) {
                        const Body &b = *bodies_[slot];
                        if (b.velocity != Vec2{} || b.angular_velocity != 0.0f) {
                            fast_moving = true;
                            break;
                        }
                    }
                }
                if (!fast_moving) {
                    for (std::size_t idx : fast_island_indices_) {
                        const auto &isl = solver_islands_[idx];
                        for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi) {
                            const Body &b = *bodies_[adaptive_island_bodies_[bi]];
                            if (b.velocity != Vec2{} || b.angular_velocity != 0.0f) {
                                fast_moving = true;
                                break;
                            }
                        }
                        if (fast_moving) break;
                    }
                }

                bool refresh = false;
                if (!fast_moving) {
                    CcdStatistics idle;
                    idle.advanced_time = fast_window;
                    ccd_frame_totals_.accumulate(idle);
                    ++step_statistics_.stationary_steps;
                } else if (config_.ccd.enabled) {
                    if (!slow_island_indices_.empty())
                        mask_island_velocities(slow_island_indices_, saved_slow_motions_);
                    auto ccd_start = detail_clock();
                    refresh = step_continuous(fast_window);
                    step_statistics_.ccd_ms += milliseconds(ccd_start);
                    ccd_frame_totals_.accumulate(ccd_statistics_);
                    any_moved_this_frame = true;
                    if (!slow_island_indices_.empty())
                        restore_masked_velocities(saved_slow_motions_);
                } else {
                    auto advance_body = [&](Body &b) {
                        if (b.velocity.x == 0 && b.velocity.y == 0 && b.angular_velocity == 0)
                            return;
                        b.transform.position += b.velocity * fast_window;
                        if (b.angular_velocity != 0) b.rotate_by(b.angular_velocity * fast_window);
                        any_moved_this_frame = true;
                        if (!config_.track_direct_field_writes)
                            engine_mutations_.mark(b.slot);
                    };
                    for (std::size_t slot : free_dynamic_bodies_) advance_body(*bodies_[slot]);
                    for (std::size_t idx : fast_island_indices_) {
                        const auto &isl = solver_islands_[idx];
                        for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi)
                            advance_body(*bodies_[adaptive_island_bodies_[bi]]);
                    }
                    if (has_kinematic_movers) {
                        for (auto &p : bodies_)
                            if (p->type == BodyType::Kinematic) advance_body(*p);
                    }
                    CcdStatistics disc;
                    disc.advanced_time = fast_window;
                    ccd_frame_totals_.accumulate(disc);
                }

                if (fast_moving) {
                    ++motion_epoch_;
                    if (moving_obstacle) sync_obstacles();
                }

                if (refresh) {
                    // A Fast/Bullet body hit a new contact. Rebuild islands and
                    // preserve Slow status for islands that were already Slow and
                    // did not merge with any Fast body or change contact count.
                    auto sw_start = detail_clock();
                    if (!slow_rescaled_back) {
                        for (std::size_t idx : slow_island_indices_)
                            scale_island_impulses(idx, slow_to_fast);
                        slow_rescaled_back = true;
                    }
                    contacts_stale_ = true;
                    build_constraints(fast_window, false, true);
                    build_solver_islands();
                    populate_adaptive_island_bodies();
                    island_states_.assign(solver_islands_.size(), AdaptiveIslandState{});
                    fast_island_indices_.clear();
                    slow_island_indices_.clear();
                    for (std::size_t i = 0; i < solver_islands_.size(); ++i) {
                        const auto &isl = solver_islands_[i];
                        const std::size_t c_count = isl.constraint_end - isl.constraint_begin;
                        bool still_slow = (isl.body_end > isl.body_begin);
                        int min_q = acfg.demote_quiet_frames;
                        for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi) {
                            const std::size_t slot = adaptive_island_bodies_[bi];
                            if (slot >= slot_bucket_.size() || slot_bucket_[slot] != 0u ||
                                slot_prev_contact_count_[slot] != c_count) {
                                still_slow = false;
                                break;
                            }
                            min_q = std::min(min_q, slot_quiet_frames_[slot]);
                        }
                        if (still_slow) {
                            island_states_[i].bucket = AdaptiveBucket::Slow;
                            island_states_[i].quiet_frames = min_q;
                            slow_island_indices_.push_back(i);
                            scale_island_impulses(i, fast_to_slow);
                        } else {
                            island_states_[i].bucket = AdaptiveBucket::Fast;
                            island_states_[i].quiet_frames = 0;
                            fast_island_indices_.push_back(i);
                            // Fix mid-step promotion gravity deficit: bodies that were
                            // in Slow and had not yet integrated gravity for substeps
                            // 0..s catch up `(s + 1) * fast_window` right now.
                            if (!slow_ran_this_frame) {
                                const float catchup_dt = float(s + 1) * fast_window;
                                for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi) {
                                    const std::size_t slot = adaptive_island_bodies_[bi];
                                    if (slot < slot_bucket_.size() && slot_bucket_[slot] == 0u) {
                                        Body &b = *bodies_[slot];
                                        if (b.is_dynamic()) {
                                            b.velocity +=
                                                (config_.gravity + b.force * b.inverse_mass) * catchup_dt;
                                            b.angular_velocity +=
                                                b.torque * b.inverse_inertia * catchup_dt;
                                            b.velocity *=
                                                std::max(0.0f, 1.0f - b.linear_damping * catchup_dt);
                                            b.angular_velocity *=
                                                std::max(0.0f, 1.0f - b.angular_damping * catchup_dt);
                                            if (b.fixed_rotation) b.angular_velocity = 0.0f;
                                        }
                                        slot_bucket_[slot] = 1u;
                                        slot_quiet_frames_[slot] = 0;
                                    }
                                }
                            }
                        }
                    }
                    slow_rescaled_back = slow_island_indices_.empty();
                    step_statistics_.bucket_switch_ms += milliseconds(sw_start);
                    solve_velocities_subset(fast_island_indices_, fast_window, false, true);
                }

                if (!fast_island_indices_.empty()) {
                    if (config_.contact_hertz > 0) {
                        solve_velocities_subset(fast_island_indices_, fast_window, false, false,
                                                relax_iterations);
                        if (!config_.interleave_joints)
                            solve_joint_velocities_for_islands(fast_island_indices_, fast_window,
                                                               relax_iterations);
                    } else {
                        any_moved_this_frame |=
                            solve_positions_subset(fast_island_indices_, fast_window, true);
                    }
                }
            }

            // --- Slow bucket (runs only on slow_substeps ticks) ---
            if (run_slow && !slow_island_indices_.empty()) {
                slow_ran_this_frame = true;
                integrate_island_forces(slow_island_indices_, slow_window, last);

                for (std::size_t idx : slow_island_indices_) {
                    const auto &isl = solver_islands_[idx];
                    for (std::size_t k = isl.joint_begin; k < isl.joint_end; ++k)
                        joints_[island_joints_[k]]->warm_start();
                }
                apply_warm_start_for_islands(slow_island_indices_);
                solve_velocities_subset(slow_island_indices_, slow_window, true);
                if (!config_.interleave_joints)
                    solve_joint_velocities_for_islands(slow_island_indices_, slow_window);

                // P3: Check if all Slow bodies are within conservative motion bound;
                // if so, skip expensive CCD sweep and integrate directly.
                bool slow_moving = false;
                float max_slow_disp = 0.0f;
                for (std::size_t idx : slow_island_indices_) {
                    const auto &isl = solver_islands_[idx];
                    for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi) {
                        const std::size_t slot = adaptive_island_bodies_[bi];
                        const Body &b = *bodies_[slot];
                        if (b.velocity.x != 0.0f || b.velocity.y != 0.0f ||
                            b.angular_velocity != 0.0f) {
                            slow_moving = true;
                            const float rad = slot < body_radius_.size() && body_radius_[slot] > 0.0f
                                                  ? body_radius_[slot]
                                                  : 0.5f;
                            const float disp =
                                (b.velocity.length() + std::abs(b.angular_velocity) * rad) *
                                slow_window;
                            if (disp > max_slow_disp) max_slow_disp = disp;
                        }
                    }
                }

                const float margin = config_.broadphase_fat_margin >= 0.0f
                                         ? config_.broadphase_fat_margin
                                         : std::max(0.02f, config_.ccd.tolerance * 4.0f);
                const bool gate_slow_ccd =
                    acfg.motion_gated_detection && max_slow_disp < 0.25f * margin;

                if (slow_moving) {
                    if (config_.ccd.enabled && !gate_slow_ccd) {
                        mask_island_velocities(fast_island_indices_, saved_fast_motions_);
                        mask_free_and_kinematic_velocities(saved_fast_motions_);
                        auto ccd_start = detail_clock();
                        (void)step_continuous(slow_window);
                        step_statistics_.ccd_ms += milliseconds(ccd_start);
                        ccd_frame_totals_.accumulate(ccd_statistics_);
                        any_moved_this_frame = true;
                        restore_masked_velocities(saved_fast_motions_);
                    } else {
                        if (gate_slow_ccd)
                            step_statistics_.gated_ccd_skips += slow_island_indices_.size();
                        for (std::size_t idx : slow_island_indices_) {
                            const auto &isl = solver_islands_[idx];
                            for (std::size_t bi = isl.body_begin; bi < isl.body_end; ++bi) {
                                Body &b = *bodies_[adaptive_island_bodies_[bi]];
                                if (b.velocity.x == 0 && b.velocity.y == 0 &&
                                    b.angular_velocity == 0)
                                    continue;
                                b.transform.position += b.velocity * slow_window;
                                if (b.angular_velocity != 0)
                                    b.rotate_by(b.angular_velocity * slow_window);
                                any_moved_this_frame = true;
                                if (!config_.track_direct_field_writes)
                                    engine_mutations_.mark(b.slot);
                            }
                        }
                    }
                    ++motion_epoch_;
                }

                if (config_.contact_hertz > 0) {
                    solve_velocities_subset(slow_island_indices_, slow_window, false, false,
                                            relax_iterations);
                    if (!config_.interleave_joints)
                        solve_joint_velocities_for_islands(slow_island_indices_, slow_window,
                                                           relax_iterations);
                } else {
                    any_moved_this_frame |=
                        solve_positions_subset(slow_island_indices_, slow_window, true);
                }
            }
        }

        // Rescale Slow islands' impulses back to fast_window units so persistent
        // cache (`save_constraints(fast_window)`) is exact across bucket transitions.
        if (!slow_rescaled_back) {
            for (std::size_t idx : slow_island_indices_)
                scale_island_impulses(idx, slow_to_fast);
        }

        update_adaptive_history(fast_window, slow_window);

        ccd_statistics_ = ccd_frame_totals_;
        ++motion_epoch_;
        contact_build_ran_ = true;
        if (any_moved_this_frame) contacts_stale_ = true;
        if (has_event_bodies || !active_contacts_.empty() || !active_triggers_.empty())
            publish_events(false);
    }
