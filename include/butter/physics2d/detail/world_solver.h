#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    // Flattened per-step velocity data for HingeJoints: eliminates virtual
    // dispatch, 20-field geometry-key validation, and per-iteration divisions.
    struct PreparedHinge {
        HingeJoint *joint{};
        std::uint32_t slot_a{}, slot_b{};
        Vec2 ra{}, rb{};
        float ma{}, mb{}, ia{}, ib{};
        float inv_k11{}, inv_k12{}, inv_k22{};
        float axial_mass{};
        float relative_angle{};
        bool has_block{};
        bool has_motor{};
        bool has_limit{};
        bool active{};
    };
    std::vector<PreparedHinge> prepared_hinges_;
    bool prepare_hinge_velocities() {
        prepared_hinges_.resize(joints_.size());
        bool has_non_hinge = false;
        for (const SolverIsland &island : solver_islands_) {
            for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                const std::size_t ji = island_joints_[k];
                auto &base = *joints_[ji];
                if (base.kind != JointKind::Hinge) {
                    has_non_hinge = true;
                    continue;
                }
                auto &j = static_cast<HingeJoint &>(base);
                auto &h = prepared_hinges_[ji];
                h.joint = &j;
                h.active = false;
                if (!j.a || !j.b)
                    continue;
                const bool mov_a = j.a->is_dynamic(), mov_b = j.b->is_dynamic();
                if (!mov_a && !mov_b) {
                    j.impulse = {};
                    j.motor_impulse = j.lower_impulse = j.upper_impulse = 0;
                    continue;
                }
                const Rot rot_a(j.a->transform.angle), rot_b(j.b->transform.angle);
                const Vec2 pa = j.a->transform.position + rotate(j.anchor_a, rot_a);
                const Vec2 pb = j.b->transform.position + rotate(j.anchor_b, rot_b);
                const Vec2 pt = (pa + pb) * 0.5f;
                h.slot_a = j.a->slot;
                h.slot_b = j.b->slot;
                h.ra = pt - j.a->center_of_mass(rot_a);
                h.rb = pt - j.b->center_of_mass(rot_b);
                h.ma = mov_a ? j.a->inverse_mass : 0.0f;
                h.mb = mov_b ? j.b->inverse_mass : 0.0f;
                h.ia = mov_a && !j.a->fixed_rotation ? j.a->inverse_inertia : 0.0f;
                h.ib = mov_b && !j.b->fixed_rotation ? j.b->inverse_inertia : 0.0f;
                const float k11 = h.ma + h.mb + h.ia * h.ra.y * h.ra.y + h.ib * h.rb.y * h.rb.y;
                const float k12 = -h.ia * h.ra.x * h.ra.y - h.ib * h.rb.x * h.rb.y;
                const float k22 = h.ma + h.mb + h.ia * h.ra.x * h.ra.x + h.ib * h.rb.x * h.rb.x;
                const float det = k11 * k22 - k12 * k12;
                h.has_block = det > 1.0e-12f;
                if (h.has_block) {
                    const float inv_det = 1.0f / det;
                    h.inv_k11 = k22 * inv_det;
                    h.inv_k12 = -k12 * inv_det;
                    h.inv_k22 = k11 * inv_det;
                }
                const float i_sum = h.ia + h.ib;
                h.axial_mass = i_sum > 0.0f ? 1.0f / i_sum : 0.0f;
                h.has_motor = j.max_motor_torque > 0.0f && h.axial_mass > 0.0f;
                if (!h.has_motor)
                    j.motor_impulse = 0.0f;
                h.has_limit = j.enable_limit && h.axial_mass > 0.0f;
                if (!h.has_limit)
                    j.lower_impulse = j.upper_impulse = 0.0f;
                else
                    h.relative_angle = j.b->transform.angle - j.a->transform.angle - j.reference_angle;
                h.active = true;
            }
        }
        return has_non_hinge;
    }
    void solve_hinge_buffered(const PreparedHinge &h, float dt, float inv_dt) {
        if (!h.active)
            return;
        auto &j = *h.joint;
        auto &sa = solver_bodies_[h.slot_a];
        auto &sb = solver_bodies_[h.slot_b];
        Vec2 va = sa.velocity, vb = sb.velocity;
        float wa = sa.angular_velocity, wb = sb.angular_velocity;
        if (h.has_motor) {
            const float cdot = wb - wa - j.motor_speed;
            float delta = -h.axial_mass * cdot;
            const float cap = j.max_motor_torque * dt;
            const float prev = j.motor_impulse;
            j.motor_impulse = std::clamp(prev + delta, -cap, cap);
            delta = j.motor_impulse - prev;
            wa -= h.ia * delta;
            wb += h.ib * delta;
        }
        if (h.has_limit) {
            float c = h.relative_angle - j.lower_angle;
            float cdot = wb - wa;
            float delta = -h.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * j.limit_bias);
            float prev = j.lower_impulse;
            j.lower_impulse = std::max(prev + delta, 0.0f);
            delta = j.lower_impulse - prev;
            wa -= h.ia * delta;
            wb += h.ib * delta;
            c = j.upper_angle - h.relative_angle;
            cdot = wa - wb;
            delta = -h.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * j.limit_bias);
            prev = j.upper_impulse;
            j.upper_impulse = std::max(prev + delta, 0.0f);
            delta = j.upper_impulse - prev;
            wa += h.ia * delta;
            wb -= h.ib * delta;
        }
        if (h.has_block) {
            const Vec2 cdot = (vb + Vec2{-wb * h.rb.y, wb * h.rb.x}) -
                              (va + Vec2{-wa * h.ra.y, wa * h.ra.x});
            const Vec2 delta{-(h.inv_k11 * cdot.x + h.inv_k12 * cdot.y),
                             -(h.inv_k12 * cdot.x + h.inv_k22 * cdot.y)};
            j.impulse += delta;
            if (h.ma > 0.0f) {
                va -= delta * h.ma;
                wa -= h.ra.cross(delta) * h.ia;
            }
            if (h.mb > 0.0f) {
                vb += delta * h.mb;
                wb += h.rb.cross(delta) * h.ib;
            }
        }
        if (h.ma > 0.0f) {
            sa.velocity = va;
            sa.angular_velocity = wa;
        }
        if (h.mb > 0.0f) {
            sb.velocity = vb;
            sb.angular_velocity = wb;
        }
    }
    void solve_hinge_direct(const PreparedHinge &h, float dt, float inv_dt) {
        if (!h.active)
            return;
        auto &j = *h.joint;
        Body &a = *j.a;
        Body &b = *j.b;
        if (h.has_motor) {
            const float cdot = b.angular_velocity - a.angular_velocity - j.motor_speed;
            float delta = -h.axial_mass * cdot;
            const float cap = j.max_motor_torque * dt;
            const float prev = j.motor_impulse;
            j.motor_impulse = std::clamp(prev + delta, -cap, cap);
            delta = j.motor_impulse - prev;
            if (h.ia > 0.0f)
                a.angular_velocity -= h.ia * delta;
            if (h.ib > 0.0f)
                b.angular_velocity += h.ib * delta;
        }
        if (h.has_limit) {
            float c = h.relative_angle - j.lower_angle;
            float cdot = b.angular_velocity - a.angular_velocity;
            float delta = -h.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * j.limit_bias);
            float prev = j.lower_impulse;
            j.lower_impulse = std::max(prev + delta, 0.0f);
            delta = j.lower_impulse - prev;
            if (h.ia > 0.0f)
                a.angular_velocity -= h.ia * delta;
            if (h.ib > 0.0f)
                b.angular_velocity += h.ib * delta;
            c = j.upper_angle - h.relative_angle;
            cdot = a.angular_velocity - b.angular_velocity;
            delta = -h.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * j.limit_bias);
            prev = j.upper_impulse;
            j.upper_impulse = std::max(prev + delta, 0.0f);
            delta = j.upper_impulse - prev;
            if (h.ia > 0.0f)
                a.angular_velocity += h.ia * delta;
            if (h.ib > 0.0f)
                b.angular_velocity -= h.ib * delta;
        }
        if (h.has_block) {
            const Vec2 cdot = point_velocity(b, h.rb) - point_velocity(a, h.ra);
            const Vec2 delta{-(h.inv_k11 * cdot.x + h.inv_k12 * cdot.y),
                             -(h.inv_k12 * cdot.x + h.inv_k22 * cdot.y)};
            j.impulse += delta;
            if (h.ma > 0.0f) {
                a.velocity -= delta * h.ma;
                a.angular_velocity -= h.ra.cross(delta) * h.ia;
            }
            if (h.mb > 0.0f) {
                b.velocity += delta * h.mb;
                b.angular_velocity += h.rb.cross(delta) * h.ib;
            }
        }
    }
    void solve_joint_velocities(float dt, int iteration_override = 0) {
        if (joints_.empty())
            return;
        auto start = detail_clock();
        const int iters = iteration_override > 0 ? iteration_override : config_.solver_iterations;
        const float inv_dt = dt > 0.0f ? 1.0f / dt : 0.0f;
        const bool has_non_hinge = prepare_hinge_velocities();
        if (!has_non_hinge && config_.buffered_velocities) {
            begin_joint_velocity_buffer();
            for (const SolverIsland &island : solver_islands_)
                for (int iteration = 0; iteration < iters; ++iteration)
                    for (std::size_t k = island.joint_begin; k < island.joint_end; ++k)
                        solve_hinge_buffered(prepared_hinges_[island_joints_[k]], dt, inv_dt);
            end_velocity_buffer();
        } else {
            for (const SolverIsland &island : solver_islands_)
                for (int iteration = 0; iteration < iters; ++iteration)
                    for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                        const std::size_t ji = island_joints_[k];
                        auto &joint = *joints_[ji];
                        if (joint.kind == JointKind::Hinge)
                            solve_hinge_direct(prepared_hinges_[ji], dt, inv_dt);
                        else if (joint.spring_stiffness <= 0 || iteration == 0)
                            joint.solve(dt);
                    }
        }
        step_statistics_.velocity_ms += milliseconds(start);
    }
    // Islands of mutually touching awake bodies. Two islands share no body, so
    // solving them one after another in any order is equivalent to one global
    // Gauss-Seidel sweep: the result is unchanged, while the work becomes
    // contiguous and an island with nothing awake in it is skipped outright.
    struct SolverIsland {
        std::size_t constraint_begin{}, constraint_end{};
        std::size_t joint_begin{}, joint_end{};
    };
    void build_solver_islands() {
        if (active_constraints_.empty() && joints_.empty() && solver_islands_.empty() &&
            config_.cache_solver_islands && previous_solver_signature_.size() == 1 &&
            previous_solver_signature_[0][0] == bodies_.size() &&
            previous_solver_signature_[0][1] == 0 && previous_solver_signature_[0][2] == 0) {
            ++step_statistics_.solver_island_reuses;
            step_statistics_.solver_islands = 0;
            return;
        }
        // Exact topology comparison, including active endpoints and dense
        // indices. Geometry/impulses may change without changing connectivity.
        island_signature_.clear();
        island_signature_.push_back({bodies_.size(), active_constraints_.size(), joints_.size(), 0});
        for (auto index : active_constraints_) {
            const auto &c = constraints_[index];
            island_signature_.push_back({index, c.a->slot, c.b->slot,
                                         std::size_t(c.a->is_dynamic()) + 2 * std::size_t(c.b->is_dynamic())});
        }
        for (const auto &j : joints_)
            island_signature_.push_back({j->a ? j->a->slot : std::size_t(-1),
                                         j->b ? j->b->slot : std::size_t(-1),
                                         j->a && j->a->is_dynamic(), j->b && j->b->is_dynamic()});
        if (config_.cache_solver_islands && island_signature_ == previous_solver_signature_) {
            ++step_statistics_.solver_island_reuses;
            step_statistics_.solver_islands = solver_islands_.size();
            return;
        }
        previous_solver_signature_ = island_signature_;
        ++step_statistics_.solver_island_builds;
        solver_islands_.clear();
        island_constraints_.clear();
        island_joints_.clear();
        step_statistics_.solver_islands = 0;
        const std::size_t slots = bodies_.size();
        const std::size_t constraint_count = active_constraints_.size();
        const std::size_t joint_count = joints_.size();
        if (slots == 0 || (constraint_count == 0 && joint_count == 0))
            return;
        island_union_.resize(slots);
        for (std::size_t i = 0; i < slots; ++i)
            island_union_[i] = i;
        auto root = [&](std::size_t i) {
            while (island_union_[i] != i) {
                island_union_[i] = island_union_[island_union_[i]];
                i = island_union_[i];
            }
            return i;
        };
        // Union first, then label: the roots handed out during the union pass
        // are not final until every edge has been processed. Only awake dynamic
        // bodies join islands: a static or kinematic body taken no velocity from
        // the solver, so merging through one (a shared floor, say) would collapse
        // the whole world into a single island for no reason.
        for (std::size_t k = 0; k < constraint_count; ++k) {
            const Constraint &c = constraints_[active_constraints_[k]];
            if (c.a->is_dynamic() && c.b->is_dynamic())
                island_union_[root(c.a->slot)] = root(c.b->slot);
        }
        for (const auto &joint : joints_) {
            if (!joint->a || !joint->b)
                continue;
            if (joint->a->is_dynamic() && joint->b->is_dynamic())
                island_union_[root(joint->a->slot)] = root(joint->b->slot);
        }
        // Label every item by an awake dynamic endpoint. `active_constraints_`
        // only holds pairs with one, so this is always defined.
        auto island_slot = [](const Body &a, const Body &b) {
            return a.is_dynamic() ? a.slot : b.slot;
        };
        island_root_.resize(constraint_count + joint_count);
        for (std::size_t k = 0; k < constraint_count; ++k) {
            const Constraint &c = constraints_[active_constraints_[k]];
            island_root_[k] = root(island_slot(*c.a, *c.b));
        }
        for (std::size_t k = 0; k < joint_count; ++k) {
            const auto &joint = *joints_[k];
            island_root_[constraint_count + k] =
                joint.a && joint.b ? root(island_slot(*joint.a, *joint.b)) : 0;
        }
        // Counting sort: count, prefix sum, scatter. Two linear passes, no
        // per-island allocation and no pointer chasing.
        auto prefix = [&](std::size_t begin, std::size_t end, std::size_t offset,
                          std::vector<std::size_t> &counts, std::vector<std::size_t> &starts) {
            counts.assign(slots, 0);
            for (std::size_t k = begin; k < end; ++k)
                ++counts[island_root_[offset + k]];
            starts.assign(slots + 1, 0);
            for (std::size_t i = 0; i < slots; ++i)
                starts[i + 1] = starts[i] + counts[i];
        };
        prefix(0, constraint_count, 0, island_constraint_counts_, island_constraint_starts_);
        prefix(0, joint_count, constraint_count, island_joint_counts_, island_joint_starts_);
        island_constraints_.resize(constraint_count);
        island_cursor_.assign(island_constraint_starts_.begin(),
                             island_constraint_starts_.end());
        // Store constraint indices, not positions in the active list: the
        // solver then reaches a constraint and its cached geometry in one hop.
        for (std::size_t k = 0; k < constraint_count; ++k)
            island_constraints_[island_cursor_[island_root_[k]]++] = active_constraints_[k];
        island_joints_.resize(joint_count);
        island_cursor_.assign(island_joint_starts_.begin(), island_joint_starts_.end());
        for (std::size_t k = 0; k < joint_count; ++k) {
            if (!joints_[k]->a || !joints_[k]->b)
                continue;
            const std::size_t r = island_root_[constraint_count + k];
            island_joints_[island_cursor_[r]++] = k;
        }
        for (std::size_t i = 0; i < slots; ++i) {
            SolverIsland island;
            island.constraint_begin = island_constraint_starts_[i];
            island.constraint_end = island_constraint_starts_[i] + island_constraint_counts_[i];
            island.joint_begin = island_joint_starts_[i];
            island.joint_end = island_joint_starts_[i] + island_joint_counts_[i];
            if (island.constraint_begin == island.constraint_end &&
                island.joint_begin == island.joint_end)
                continue;
            // A constraint only reaches this list while one of its bodies is an
            // awake dynamic, so an island with a constraint is always awake.
            bool awake = island.constraint_end > island.constraint_begin;
            for (std::size_t k = island.joint_begin; !awake && k < island.joint_end; ++k) {
                const auto &joint = *joints_[island_joints_[k]];
                awake = joint.a->is_dynamic() || joint.b->is_dynamic();
            }
            if (!awake)
                continue;
            solver_islands_.push_back(island);
        }
        step_statistics_.solver_islands = solver_islands_.size();
        if (config_.graph_colored_simd)
            build_constraint_colors();
        else
            colors_valid_ = false;
    }
    // Greedy bitmask graph coloring of active constraints. Constraints sharing
    // a color share no writable dynamic body, so each color wave can execute in
    // 4-lane SIMD packets (both 1-point and 2-point contacts) and/or across
    // worker threads without locks.
    static constexpr int kMaxColors = 32;
    struct ColorWave {
        std::size_t one_begin{}, one_end{};
        std::size_t two_begin{}, two_end{};
    };
    std::vector<std::uint32_t> body_color_mask_;
    std::vector<ColorWave> color_waves_;
    std::vector<std::size_t> color_constraints_;
    std::vector<std::size_t> color_overflow_;
    std::vector<std::size_t> color_active_islands_;
    std::array<std::vector<std::size_t>, kMaxColors> color_buckets_one_, color_buckets_two_;
    bool colors_valid_{false};
    void build_constraint_colors() {
        color_waves_.clear();
        color_constraints_.clear();
        color_overflow_.clear();
        const std::size_t slots = bodies_.size();
        if (active_constraints_.empty() || slots == 0) {
            colors_valid_ = true;
            return;
        }
        // At substeps == 1 with rigid contacts, intra-island Red-Black coloring
        // breaks bottom-up Gauss-Seidel propagation on tall monolithic stacks.
        // Pack waves strictly across disjoint islands in that regime so every
        // island preserves its exact original sequential order while independent
        // islands still run in 4-lane SIMD packets and parallel waves.
        // Intra-island graph coloring activates with substeps > 1 or soft
        // contacts (`contact_hertz > 0`), where sub-stepped/soft solves stay
        // convergent under colored sweeps.
        const bool allow_intra_island = config_.substeps > 1 || config_.contact_hertz > 0;
        if (!allow_intra_island) {
            if (solver_islands_.size() < 4) {
                colors_valid_ = true;
                return;
            }
            color_active_islands_.clear();
            for (std::size_t i = 0; i < solver_islands_.size(); ++i)
                if (solver_islands_[i].constraint_begin < solver_islands_[i].constraint_end)
                    color_active_islands_.push_back(i);
            std::size_t step = 0;
            while (color_active_islands_.size() >= 4) {
                auto &ones = color_buckets_one_[0];
                auto &twos = color_buckets_two_[0];
                ones.clear();
                twos.clear();
                std::size_t write = 0;
                for (std::size_t idx : color_active_islands_) {
                    const auto &isl = solver_islands_[idx];
                    const std::size_t pos = isl.constraint_begin + step;
                    const std::size_t ci = island_constraints_[pos];
                    if (constraints_[ci].count == 2)
                        twos.push_back(ci);
                    else
                        ones.push_back(ci);
                    if (pos + 1 < isl.constraint_end)
                        color_active_islands_[write++] = idx;
                }
                color_active_islands_.resize(write);
                ColorWave w;
                w.one_begin = color_constraints_.size();
                for (std::size_t ci : ones)
                    color_constraints_.push_back(ci);
                w.one_end = color_constraints_.size();
                w.two_begin = color_constraints_.size();
                for (std::size_t ci : twos)
                    color_constraints_.push_back(ci);
                w.two_end = color_constraints_.size();
                if (w.one_begin != w.one_end || w.two_begin != w.two_end)
                    color_waves_.push_back(w);
                ++step;
            }
            for (std::size_t idx : color_active_islands_) {
                const auto &isl = solver_islands_[idx];
                for (std::size_t pos = isl.constraint_begin + step; pos < isl.constraint_end; ++pos)
                    color_overflow_.push_back(island_constraints_[pos]);
            }
            colors_valid_ = true;
            return;
        }
        body_color_mask_.assign(slots, 0u);
        int max_color = -1;
        for (int c = 0; c < kMaxColors; ++c) {
            color_buckets_one_[c].clear();
            color_buckets_two_[c].clear();
        }
        for (std::size_t ci : island_constraints_) {
            const Constraint &c = constraints_[ci];
            std::uint32_t used = 0;
            const bool dyn_a = c.a->is_dynamic();
            const bool dyn_b = c.b->is_dynamic();
            if (dyn_a)
                used |= body_color_mask_[c.a->slot];
            if (dyn_b)
                used |= body_color_mask_[c.b->slot];
            const std::uint32_t avail = ~used;
            if (avail == 0) {
                color_overflow_.push_back(ci);
                continue;
            }
            const int color = std::countr_zero(avail);
            if (dyn_a)
                body_color_mask_[c.a->slot] |= (1u << color);
            if (dyn_b)
                body_color_mask_[c.b->slot] |= (1u << color);
            if (color > max_color)
                max_color = color;
            if (c.count == 2)
                color_buckets_two_[color].push_back(ci);
            else
                color_buckets_one_[color].push_back(ci);
        }
        color_constraints_.reserve(island_constraints_.size());
        for (int color = 0; color <= max_color; ++color) {
            ColorWave w;
            w.one_begin = color_constraints_.size();
            for (std::size_t ci : color_buckets_one_[color])
                color_constraints_.push_back(ci);
            w.one_end = color_constraints_.size();
            w.two_begin = color_constraints_.size();
            for (std::size_t ci : color_buckets_two_[color])
                color_constraints_.push_back(ci);
            w.two_end = color_constraints_.size();
            if (w.one_begin != w.one_end || w.two_begin != w.two_end)
                color_waves_.push_back(w);
        }
        colors_valid_ = true;
    }
    ContactSoftness softness_;
    ContactSoftness static_softness_;
    bool soft_bias_{false};
    float body_projection_radius(std::size_t index) const {
        if (!config_.ccd.enabled || index >= body_bounds_.size())
            return -1.0f;
        if (index < body_radius_.size() && body_radius_[index] >= 0.0f)
            return body_radius_[index];
        return compute_body_radius(index);
    }
    void solve_velocities(float dt, bool use_bias = true, bool post_integration = false,
                          int iteration_override = 0) {
        auto start = detail_clock();
        const int iters = iteration_override > 0 ? iteration_override : config_.solver_iterations;
        soft_bias_ = use_bias && config_.contact_hertz > 0;
        softness_ = soft_bias_ ? ContactSoftness::make(config_.contact_hertz, config_.contact_damping_ratio, dt)
                              : ContactSoftness{};
        static_softness_ = soft_bias_
                               ? ContactSoftness::make(2.0f * config_.contact_hertz,
                                                       config_.contact_damping_ratio, dt)
                               : ContactSoftness{};
        if (active_constraints_.empty() && (!config_.interleave_joints || joints_.empty())) {
            step_statistics_.velocity_ms += milliseconds(start);
            return;
        }
        // Only skip a post-integration pass when it is a mathematical no-op:
        // contacts did not change, bias/softness are inactive, every endpoint
        // velocity in the island is exact zero, and no point carries a non-zero
        // restitution target. Any residual velocity (even 1 ulp) still runs.
        auto constraint_active_in_post_pass = [&](std::size_t ci) -> bool {
            const auto &c = constraints_[ci];
            auto moving = [](const Body &b) {
                return (b.is_dynamic() || b.type == BodyType::Kinematic) &&
                       (b.velocity.x != 0.0f || b.velocity.y != 0.0f || b.angular_velocity != 0.0f);
            };
            if (moving(*c.a) || moving(*c.b))
                return true;
            const auto *hot = points_.hot.data() + c.point_begin;
            for (int k = 0; k < c.count; ++k)
                if (hot[k].target != 0.0f)
                    return true;
            return false;
        };
        const bool skip_unmoved =
            post_integration && !use_bias && config_.contact_hertz <= 0 && !ccd_all_moved_ &&
            !contact_build_ran_;
        if (skip_unmoved) {
            bool any_moved = false;
            for (auto index : active_constraints_) {
                if (constraint_active_in_post_pass(index)) {
                    any_moved = true;
                    break;
                }
            }
            if (!any_moved && (!config_.interleave_joints || joints_.empty())) {
                step_statistics_.velocity_ms += milliseconds(start);
                return;
            }
        }
        build_velocity_geometry(dt);
        if (config_.interleave_joints && !joints_.empty())
            prepare_hinge_velocities();
        const float inv_dt = dt > 0.0f ? 1.0f / dt : 0.0f;
        begin_velocity_buffer();
        auto island_active_in_pass = [&](std::size_t index) {
            if (!skip_unmoved)
                return true;
            const auto &island = solver_islands_[index];
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                if (constraint_active_in_post_pass(island_constraints_[k]))
                    return true;
            }
            if (config_.interleave_joints && island.joint_begin < island.joint_end)
                return true;
            return false;
        };
        auto solve_island = [&](std::size_t index) {
            if (!island_active_in_pass(index))
                return;
            const auto &island = solver_islands_[index];
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                    solve_velocity(island_constraints_[k]);
                if (!config_.interleave_joints)
                    continue;
                // The island's own joints, in the same sweep. Springs fold their
                // whole response into solve(), so they run once per step.
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    const std::size_t ji = island_joints_[k];
                    auto &joint = *joints_[ji];
                    if (joint.kind == JointKind::Hinge)
                        solve_hinge_direct(prepared_hinges_[ji], dt, inv_dt);
                    else if (joint.spring_stiffness <= 0 || iteration == 0)
                        joint.solve(dt);
                }
            }
        };
        if (config_.graph_colored_simd && velocity_buffer_active_ && !config_.interleave_joints &&
            !active_constraints_.empty() && !colors_valid_)
            build_constraint_colors();
        if (config_.graph_colored_simd && velocity_buffer_active_ && !config_.interleave_joints &&
            !color_waves_.empty()) {
            step_statistics_.color_waves = color_waves_.size();
            auto run_one_range = [&](std::size_t begin, std::size_t end) {
                std::size_t k = begin;
                while (k + 4 <= end) {
                    const std::array<std::size_t, 4> idx{
                        color_constraints_[k], color_constraints_[k + 1],
                        color_constraints_[k + 2], color_constraints_[k + 3]};
                    if (velocity_geometry_[idx[0]].movable && velocity_geometry_[idx[1]].movable &&
                        velocity_geometry_[idx[2]].movable && velocity_geometry_[idx[3]].movable) {
                        solve_velocity_packet(idx);
                        k += 4;
                    } else {
                        solve_velocity(color_constraints_[k++]);
                    }
                }
                while (k < end)
                    solve_velocity(color_constraints_[k++]);
            };
            auto run_two_range = [&](std::size_t begin, std::size_t end) {
                std::size_t k = begin;
                while (k + 4 <= end) {
                    const std::array<std::size_t, 4> idx{
                        color_constraints_[k], color_constraints_[k + 1],
                        color_constraints_[k + 2], color_constraints_[k + 3]};
                    if (velocity_geometry_[idx[0]].movable && velocity_geometry_[idx[1]].movable &&
                        velocity_geometry_[idx[2]].movable && velocity_geometry_[idx[3]].movable) {
                        solve_velocity_packet_2pt(idx);
                        k += 4;
                    } else {
                        solve_velocity(color_constraints_[k++]);
                    }
                }
                while (k < end)
                    solve_velocity(color_constraints_[k++]);
            };
            std::size_t packets_per_iter = 0;
            for (const ColorWave &w : color_waves_)
                packets_per_iter += (w.one_end - w.one_begin) / 4 + (w.two_end - w.two_begin) / 4;
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (const ColorWave &w : color_waves_) {
                    const std::size_t n1 = w.one_end - w.one_begin;
                    if (n1 > 0) {
                        if (config_.parallel_for && n1 >= 64) {
                            constexpr std::size_t kChunk = 16;
                            const std::size_t chunks = (n1 + kChunk - 1) / kChunk;
                            config_.parallel_for(chunks, [&](std::size_t c) {
                                const std::size_t b = w.one_begin + c * kChunk;
                                const std::size_t e = std::min(w.one_end, b + kChunk);
                                run_one_range(b, e);
                            });
                        } else {
                            run_one_range(w.one_begin, w.one_end);
                        }
                    }
                    const std::size_t n2 = w.two_end - w.two_begin;
                    if (n2 > 0) {
                        if (config_.parallel_for && n2 >= 64) {
                            constexpr std::size_t kChunk = 16;
                            const std::size_t chunks = (n2 + kChunk - 1) / kChunk;
                            config_.parallel_for(chunks, [&](std::size_t c) {
                                const std::size_t b = w.two_begin + c * kChunk;
                                const std::size_t e = std::min(w.two_end, b + kChunk);
                                run_two_range(b, e);
                            });
                        } else {
                            run_two_range(w.two_begin, w.two_end);
                        }
                    }
                }
                for (std::size_t ci : color_overflow_)
                    solve_velocity(ci);
            }
            step_statistics_.simd_packets += packets_per_iter;
        } else if (config_.simd_contacts && velocity_buffer_active_) {
            std::size_t i = 0;
            while (i < solver_islands_.size()) {
                std::array<std::size_t, 4> indices{};
                bool packet = i + 4 <= solver_islands_.size();
                for (std::size_t lane = 0; packet && lane < 4; ++lane) {
                    const auto &island = solver_islands_[i + lane];
                    packet = island.constraint_end == island.constraint_begin + 1 &&
                             island.joint_begin == island.joint_end;
                    if (packet) {
                        indices[lane] = island_constraints_[island.constraint_begin];
                        packet = constraints_[indices[lane]].count == 1 && velocity_geometry_[indices[lane]].movable;
                    }
                }
                if (packet) {
                    for (int iteration = 0; iteration < iters; ++iteration)
                        solve_velocity_packet(indices);
                    ++step_statistics_.simd_packets;
                    i += 4;
                } else solve_island(i++);
            }
        } else if (config_.parallel_for && velocity_buffer_active_ && solver_islands_.size() > 1)
            config_.parallel_for(solver_islands_.size(), solve_island);
        else
            for (std::size_t i = 0; i < solver_islands_.size(); ++i)
                solve_island(i);
        end_velocity_buffer();
        step_statistics_.velocity_ms += milliseconds(start);
    }
    void build_velocity_geometry(float dt) {
        // Transforms and mass properties are constant throughout this velocity pass.
        // Rebuild after integration; never reuse these values for position corrections.
        //
        // The cache is keyed by constraint index so the solver reaches a
        // constraint and its geometry in one hop. It is only grown while there
        // is something to solve: `constraints_` keeps every sleeping pair too,
        // and value-initialising that much storage on a resting step would cost
        // more than the whole solve.
        //
        // A positive `contact_stiffness` relaxes the normal constraint's
        // increment by `K / (K + gamma)` with `gamma = 1 / (dt^2 * stiffness)`.
        // This legacy parameter is not a spring. The friction constraint is relaxed with the
        // same term so the ratio between them stays what the friction
        // coefficient says.
        const float gamma =
            config_.contact_stiffness > 0 && config_.contact_hertz <= 0 && dt > 0
                ? 1.0f / (dt * dt * config_.contact_stiffness)
                : 0.0f;
        if (active_constraints_.empty()) {
            velocity_geometry_.clear();
            return;
        }
        velocity_geometry_.resize(constraints_.size());
        for (auto index : active_constraints_) {
            auto &c = constraints_[index];
            auto &g = velocity_geometry_[index];
            float ma = inv_mass(*c.a), mb = inv_mass(*c.b), ia = inv_inertia(*c.a),
                  ib = inv_inertia(*c.b);
            g.movable = ma + mb > 0;
            g.tangent = {-c.normal.y, c.normal.x};
            g.normal = c.normal;
            g.a = c.a;
            g.b = c.b;
            g.slot_a = c.a->slot;
            g.slot_b = c.b->slot;
            g.inv_mass_a = ma;
            g.inv_inertia_a = ia;
            g.inv_mass_b = mb;
            g.inv_inertia_b = ib;
            g.friction = c.friction;
            g.point_begin = c.point_begin;
            g.count = c.count;
            const Rot rot_a(c.a->transform.angle), rot_b(c.b->transform.angle);
            for (int k = 0; k < c.count; ++k) {
                const auto point = points_.at(std::size_t(c.point_begin + k));
                g.ra[k] = rotate(point.local_a, rot_a);
                g.rb[k] = rotate(point.local_b, rot_b);
                g.bias[k] = 0;
                if (soft_bias_ || config_.lightweight_substeps) {
                    const float separation = (c.b->center_of_mass(rot_b) + g.rb[k] -
                                              c.a->center_of_mass(rot_a) - g.ra[k]).dot(c.normal);
                    if (separation > 0) {
                        g.bias[k] = separation / dt;
                    } else if (soft_bias_) {
                        const auto &soft = (ma == 0 || mb == 0) ? static_softness_ : softness_;
                        g.bias[k] = std::max(-config_.max_position_correction / dt,
                                             soft.bias_rate * std::min(0.0f, separation + .001f));
                    }
                }
                float na = g.ra[k].cross(c.normal), nb = g.rb[k].cross(c.normal),
                      sa = g.ra[k].cross(g.tangent), sb = g.rb[k].cross(g.tangent);
                g.normal_mass[k] = ma + mb + ia * na * na + ib * nb * nb + gamma;
                const float tangent_mass = ma + mb + ia * sa * sa + ib * sb * sb + gamma;
                // The denominators are strictly positive whenever the
                // constraint is movable (they are a sum of inverse masses and
                // non-negative terms); zero only where `movable` already
                // stops the sweep, and 1/0 must not be written either way.
                g.normal_inv[k] = g.normal_mass[k] > 0 ? 1.0f / g.normal_mass[k] : 0.0f;
                g.tangent_inv[k] = tangent_mass > 0 ? 1.0f / tangent_mass : 0.0f;
            }
            if (c.count == 2) {
                float a0 = g.ra[0].cross(c.normal), a1 = g.ra[1].cross(c.normal),
                      b0 = g.rb[0].cross(c.normal), b1 = g.rb[1].cross(c.normal);
                g.k01 = ma + mb + ia * a0 * a1 + ib * b0 * b1;
                g.determinant = g.normal_mass[0] * g.normal_mass[1] - g.k01 * g.k01;
                // The sweep only uses the reciprocal behind the same gate it
                // used to divide behind: `det > 1e-8f`.
                g.inv_determinant = g.determinant > 1e-8f ? 1.0f / g.determinant : 0.0f;
            }
        }
    }
    // One constraint, one solver iteration. `index` addresses `constraints_`
    // and the cached velocity geometry directly, so the island lists stay
    // plain integer arrays. The sweep itself reads only the geometry cache:
    // every field it needs off the constraint and its two bodies was copied
    // in by `build_velocity_geometry`, and none of it can change inside the
    // velocity phase.
    void solve_velocity(std::size_t index) {
        const auto &g = velocity_geometry_[index];
        if (!g.movable)
            return;
        auto *hot = points_.hot.data() + g.point_begin;
        if (velocity_buffer_active_) {
            auto &sa = solver_bodies_[g.slot_a];
            auto &sb = solver_bodies_[g.slot_b];
            Vec2 va = sa.velocity, vb = sb.velocity;
            float wa = sa.angular_velocity, wb = sb.angular_velocity;
            const Vec2 normal = g.normal, tangent = g.tangent;
            const float ma = g.inv_mass_a, ia = g.inv_inertia_a;
            const float mb = g.inv_mass_b, ib = g.inv_inertia_b;
            auto rel_vel = [&](Vec2 ra, Vec2 rb) -> Vec2 {
                return (vb + Vec2{-wb * rb.y, wb * rb.x}) - (va + Vec2{-wa * ra.y, wa * ra.x});
            };
            auto apply_reg = [&](Vec2 ra, Vec2 rb, Vec2 impulse) {
                if (ma > 0) {
                    va -= impulse * ma;
                    wa -= ra.cross(impulse) * ia;
                }
                if (mb > 0) {
                    vb += impulse * mb;
                    wb += rb.cross(impulse) * ib;
                }
            };
            const auto &soft = (ma == 0 || mb == 0) ? static_softness_ : softness_;
            if (g.count == 2 && g.determinant > 1e-8f) {
                const Vec2 ra0 = g.ra[0], rb0 = g.rb[0], ra1 = g.ra[1], rb1 = g.rb[1];
                const float k00 = g.normal_mass[0], k11 = g.normal_mass[1], k01 = g.k01;
                if (config_.contact_hertz > 0) {
                    for (int k = 0; k < 2; ++k) {
                        auto &p = hot[k];
                        const Vec2 ra = g.ra[k], rb = g.rb[k];
                        const Vec2 rv = rel_vel(ra, rb);
                        const float previous = p.tangent_impulse;
                        const float limit = g.friction * p.normal_impulse;
                        p.tangent_impulse =
                            std::clamp(previous - rv.dot(tangent) * g.tangent_inv[k], -limit, limit);
                        apply_reg(ra, rb, tangent * (p.tangent_impulse - previous));
                    }
                    const float vn0 = rel_vel(ra0, rb0).dot(normal);
                    const float vn1 = rel_vel(ra1, rb1).dot(normal);
                    const float rhs0 = hot[0].target - vn0 - g.bias[0];
                    const float rhs1 = hot[1].target - vn1 - g.bias[1];
                    const float d0 = soft.mass_scale * (k11 * rhs0 - k01 * rhs1) * g.inv_determinant -
                                     soft.impulse_scale * hot[0].normal_impulse;
                    const float d1 = soft.mass_scale * (k00 * rhs1 - k01 * rhs0) * g.inv_determinant -
                                     soft.impulse_scale * hot[1].normal_impulse;
                    if (hot[0].normal_impulse + d0 >= 0 && hot[1].normal_impulse + d1 >= 0) {
                        hot[0].normal_impulse += d0;
                        hot[1].normal_impulse += d1;
                        apply_reg(ra0, rb0, normal * d0);
                        apply_reg(ra1, rb1, normal * d1);
                    } else {
                        for (int k = 0; k < 2; ++k) {
                            auto &p = hot[k];
                            const Vec2 ra = g.ra[k], rb = g.rb[k];
                            const Vec2 rv = rel_vel(ra, rb);
                            const float previous = p.normal_impulse;
                            const float delta = soft.mass_scale *
                                (p.target - rv.dot(normal) - g.bias[k]) / g.normal_mass[k] -
                                soft.impulse_scale * previous;
                            p.normal_impulse = std::max(0.0f, previous + delta);
                            apply_reg(ra, rb, normal * (p.normal_impulse - previous));
                        }
                    }
                    if (ma > 0) {
                        sa.velocity = va;
                        sa.angular_velocity = wa;
                    }
                    if (mb > 0) {
                        sb.velocity = vb;
                        sb.angular_velocity = wb;
                    }
                    return;
                }
                // Full 4-case 2x2 block LCP for rigid two-point contacts (Box2D style).
                const float a0 = hot[0].normal_impulse, a1 = hot[1].normal_impulse;
                const float vn0 = rel_vel(ra0, rb0).dot(normal);
                const float vn1 = rel_vel(ra1, rb1).dot(normal);
                const float t0 = hot[0].target - g.bias[0];
                const float t1 = hot[1].target - g.bias[1];
                const float d0 = (k11 * (t0 - vn0) - k01 * (t1 - vn1)) * g.inv_determinant;
                const float d1 = (k00 * (t1 - vn1) - k01 * (t0 - vn0)) * g.inv_determinant;
                float x0 = a0 + d0, x1 = a1 + d1;
                bool solved_block = (x0 >= 0.0f && x1 >= 0.0f);
                if (!solved_block) {
                    const float b0 = (vn0 - t0) - (k00 * a0 + k01 * a1);
                    const float b1 = (vn1 - t1) - (k01 * a0 + k11 * a1);
                    // Case 2: x0 >= 0, x1 = 0
                    x0 = -b0 * g.normal_inv[0];
                    x1 = 0.0f;
                    if (x0 >= 0.0f && k01 * x0 + b1 >= 0.0f) {
                        solved_block = true;
                    } else {
                        // Case 3: x0 = 0, x1 >= 0
                        x0 = 0.0f;
                        x1 = -b1 * g.normal_inv[1];
                        if (x1 >= 0.0f && k01 * x1 + b0 >= 0.0f) {
                            solved_block = true;
                        } else if (b0 >= 0.0f && b1 >= 0.0f) {
                            // Case 4: x0 = 0, x1 = 0
                            x0 = 0.0f;
                            x1 = 0.0f;
                            solved_block = true;
                        }
                    }
                }
                if (solved_block) {
                    const float dd0 = x0 - a0, dd1 = x1 - a1;
                    hot[0].normal_impulse = x0;
                    hot[1].normal_impulse = x1;
                    apply_reg(ra0, rb0, normal * dd0);
                    apply_reg(ra1, rb1, normal * dd1);
                    for (int k = 0; k < 2; ++k) {
                        auto &p = hot[k];
                        const Vec2 ra = g.ra[k], rb = g.rb[k];
                        const Vec2 rv = rel_vel(ra, rb);
                        const float previous = p.tangent_impulse;
                        const float limit = g.friction * p.normal_impulse;
                        p.tangent_impulse =
                            std::clamp(previous - rv.dot(tangent) * g.tangent_inv[k], -limit, limit);
                        apply_reg(ra, rb, tangent * (p.tangent_impulse - previous));
                    }
                    if (ma > 0) {
                        sa.velocity = va;
                        sa.angular_velocity = wa;
                    }
                    if (mb > 0) {
                        sb.velocity = vb;
                        sb.angular_velocity = wb;
                    }
                    return;
                }
            }
            for (int k = 0; k < g.count; ++k) {
                auto &p = hot[k];
                const Vec2 ra = g.ra[k], rb = g.rb[k];
                Vec2 rv = rel_vel(ra, rb);
                float previous = p.normal_impulse;
                const float delta = soft.mass_scale *
                    (p.target - rv.dot(normal) - g.bias[k]) * g.normal_inv[k] - soft.impulse_scale * previous;
                p.normal_impulse = std::max(0.0f, previous + delta);
                apply_reg(ra, rb, normal * (p.normal_impulse - previous));
                rv = rel_vel(ra, rb);
                previous = p.tangent_impulse;
                const float limit = g.friction * p.normal_impulse;
                p.tangent_impulse =
                    std::clamp(previous - rv.dot(tangent) * g.tangent_inv[k], -limit, limit);
                apply_reg(ra, rb, tangent * (p.tangent_impulse - previous));
            }
            if (ma > 0) {
                sa.velocity = va;
                sa.angular_velocity = wa;
            }
            if (mb > 0) {
                sb.velocity = vb;
                sb.angular_velocity = wb;
            }
            return;
        }
        const auto &soft = (g.inv_mass_a == 0 || g.inv_mass_b == 0) ? static_softness_ : softness_;
        if (g.count == 2 && g.determinant > 1e-8f) {
            Vec2 ra0 = g.ra[0], rb0 = g.rb[0], ra1 = g.ra[1], rb1 = g.rb[1];
            float k00 = g.normal_mass[0], k11 = g.normal_mass[1], k01 = g.k01;
            auto &p0 = hot[0];
            auto &p1 = hot[1];
            if (config_.contact_hertz > 0) {
                for (int k = 0; k < 2; ++k) {
                    auto &p = hot[k];
                    Vec2 ra = g.ra[k], rb = g.rb[k];
                    Vec2 rv = solver_point_velocity(g, true, rb) - solver_point_velocity(g, false, ra);
                    float previous = p.tangent_impulse;
                    float limit = g.friction * p.normal_impulse;
                    p.tangent_impulse =
                        std::clamp(previous - rv.dot(g.tangent) * g.tangent_inv[k], -limit, limit);
                    apply_geometry(g, ra, rb, g.tangent * (p.tangent_impulse - previous));
                }
                const float vn0 = (solver_point_velocity(g, true, rb0) - solver_point_velocity(g, false, ra0)).dot(g.normal);
                const float vn1 = (solver_point_velocity(g, true, rb1) - solver_point_velocity(g, false, ra1)).dot(g.normal);
                const float rhs0 = p0.target - vn0 - g.bias[0];
                const float rhs1 = p1.target - vn1 - g.bias[1];
                const float d0 = soft.mass_scale * (k11 * rhs0 - k01 * rhs1) * g.inv_determinant -
                                 soft.impulse_scale * p0.normal_impulse;
                const float d1 = soft.mass_scale * (k00 * rhs1 - k01 * rhs0) * g.inv_determinant -
                                 soft.impulse_scale * p1.normal_impulse;
                if (p0.normal_impulse + d0 >= 0 && p1.normal_impulse + d1 >= 0) {
                    p0.normal_impulse += d0;
                    p1.normal_impulse += d1;
                    apply_geometry(g, ra0, rb0, g.normal * d0);
                    apply_geometry(g, ra1, rb1, g.normal * d1);
                } else {
                    for (int k = 0; k < 2; ++k) {
                        auto &p = hot[k];
                        Vec2 ra = g.ra[k], rb = g.rb[k];
                        Vec2 rv = solver_point_velocity(g, true, rb) - solver_point_velocity(g, false, ra);
                        float previous = p.normal_impulse;
                        const float delta = soft.mass_scale *
                            (p.target - rv.dot(g.normal) - g.bias[k]) / g.normal_mass[k] -
                            soft.impulse_scale * previous;
                        p.normal_impulse = std::max(0.0f, previous + delta);
                        apply_geometry(g, ra, rb, g.normal * (p.normal_impulse - previous));
                    }
                }
                return;
            }
            const float a0 = p0.normal_impulse, a1 = p1.normal_impulse;
            const float vn0 = (solver_point_velocity(g, true, rb0) - solver_point_velocity(g, false, ra0)).dot(g.normal);
            const float vn1 = (solver_point_velocity(g, true, rb1) - solver_point_velocity(g, false, ra1)).dot(g.normal);
            const float t0 = p0.target - g.bias[0];
            const float t1 = p1.target - g.bias[1];
            const float d0 = (k11 * (t0 - vn0) - k01 * (t1 - vn1)) * g.inv_determinant;
            const float d1 = (k00 * (t1 - vn1) - k01 * (t0 - vn0)) * g.inv_determinant;
            float x0 = a0 + d0, x1 = a1 + d1;
            bool solved_block = (x0 >= 0.0f && x1 >= 0.0f);
            if (!solved_block) {
                const float b0 = (vn0 - t0) - (k00 * a0 + k01 * a1);
                const float b1 = (vn1 - t1) - (k01 * a0 + k11 * a1);
                x0 = -b0 * g.normal_inv[0];
                x1 = 0.0f;
                if (x0 >= 0.0f && k01 * x0 + b1 >= 0.0f) {
                    solved_block = true;
                } else {
                    x0 = 0.0f;
                    x1 = -b1 * g.normal_inv[1];
                    if (x1 >= 0.0f && k01 * x1 + b0 >= 0.0f) {
                        solved_block = true;
                    } else if (b0 >= 0.0f && b1 >= 0.0f) {
                        x0 = 0.0f;
                        x1 = 0.0f;
                        solved_block = true;
                    }
                }
            }
            if (solved_block) {
                const float dd0 = x0 - a0, dd1 = x1 - a1;
                p0.normal_impulse = x0;
                p1.normal_impulse = x1;
                apply_geometry(g, ra0, rb0, g.normal * dd0);
                apply_geometry(g, ra1, rb1, g.normal * dd1);
                for (int k = 0; k < 2; ++k) {
                    auto &p = hot[k];
                    Vec2 ra = g.ra[k], rb = g.rb[k];
                    Vec2 rv = solver_point_velocity(g, true, rb) - solver_point_velocity(g, false, ra);
                    float previous = p.tangent_impulse;
                    float limit = g.friction * p.normal_impulse;
                    p.tangent_impulse =
                        std::clamp(previous - rv.dot(g.tangent) * g.tangent_inv[k], -limit, limit);
                    apply_geometry(g, ra, rb, g.tangent * (p.tangent_impulse - previous));
                }
                return;
            }
        }
        for (int k = 0; k < g.count; ++k) {
            auto &p = hot[k];
            Vec2 ra = g.ra[k], rb = g.rb[k];
            Vec2 rv = solver_point_velocity(g, true, rb) - solver_point_velocity(g, false, ra);
            float previous = p.normal_impulse;
            const float delta = soft.mass_scale *
                (p.target - rv.dot(g.normal) - g.bias[k]) * g.normal_inv[k] - soft.impulse_scale * previous;
            p.normal_impulse = std::max(0.0f, previous + delta);
            apply_geometry(g, ra, rb, g.normal * (p.normal_impulse - previous));
            Vec2 tangent = g.tangent;
            rv = solver_point_velocity(g, true, rb) - solver_point_velocity(g, false, ra);
            previous = p.tangent_impulse;
            float limit = g.friction * p.normal_impulse;
            p.tangent_impulse =
                std::clamp(previous - rv.dot(tangent) * g.tangent_inv[k], -limit, limit);
            apply_geometry(g, ra, rb, tangent * (p.tangent_impulse - previous));
        }
    }
    // Point velocity of a cached geometry's endpoint. The buffered read never
    // touches the Body: the slot was copied into the geometry.
    Vec2 solver_point_velocity(const VelocityGeometry &g, bool second, Vec2 r) const {
        if (!velocity_buffer_active_) {
            const Body &b = second ? *g.b : *g.a;
            return point_velocity(b, r);
        }
        const auto &s = solver_bodies_[second ? g.slot_b : g.slot_a];
        return s.velocity + Vec2{-s.angular_velocity * r.y, s.angular_velocity * r.x};
    }
    // Impulse application for the velocity sweep, reading only the cached
    // geometry. The mass properties were copied in after the last change to
    // them and nothing inside the velocity phase can change them, so the
    // copies are authoritative for the whole sweep.
    void apply_geometry(const VelocityGeometry &g, Vec2 ra, Vec2 rb, Vec2 impulse) {
        if (velocity_buffer_active_) {
            if (g.inv_mass_a > 0) {
                auto &a = solver_bodies_[g.slot_a];
                a.velocity -= impulse * g.inv_mass_a;
                a.angular_velocity -= ra.cross(impulse) * g.inv_inertia_a;
            }
            if (g.inv_mass_b > 0) {
                auto &b = solver_bodies_[g.slot_b];
                b.velocity += impulse * g.inv_mass_b;
                b.angular_velocity += rb.cross(impulse) * g.inv_inertia_b;
            }
            return;
        }
        if (g.inv_mass_a > 0) {
            g.a->velocity -= impulse * g.inv_mass_a;
            g.a->angular_velocity -= ra.cross(impulse) * g.inv_inertia_a;
        }
        if (g.inv_mass_b > 0) {
            g.b->velocity += impulse * g.inv_mass_b;
            g.b->angular_velocity += rb.cross(impulse) * g.inv_inertia_b;
        }
    }
    void solve_velocity_packet(const std::array<std::size_t, 4> &indices) {
        const ContactSoftness *soft_ptr = &softness_;
        if (soft_bias_) {
            const auto &g0 = velocity_geometry_[indices[0]];
            const bool is_static0 = (g0.inv_mass_a == 0 || g0.inv_mass_b == 0);
            for (int lane = 1; lane < 4; ++lane) {
                const auto &gl = velocity_geometry_[indices[lane]];
                if ((gl.inv_mass_a == 0 || gl.inv_mass_b == 0) != is_static0) {
                    for (int k = 0; k < 4; ++k)
                        solve_velocity(indices[k]);
                    return;
                }
            }
            soft_ptr = is_static0 ? &static_softness_ : &softness_;
        }
        using solver_detail::Lanes;
        Lanes previous{}, target{}, speed{}, bias{}, mass{}, limit{};
        for (int lane = 0; lane < 4; ++lane) {
            const auto &g = velocity_geometry_[indices[lane]];
            const auto &p = points_.hot[std::size_t(g.point_begin)];
            previous[lane] = p.normal_impulse; target[lane] = p.target;
            speed[lane] = (solver_point_velocity(g, true, g.rb[0]) - solver_point_velocity(g, false, g.ra[0])).dot(g.normal);
            bias[lane] = g.bias[0]; mass[lane] = g.normal_inv[0];
        }
        const auto normal = solver_detail::normal_packet(previous, target, speed, bias, mass,
                                                         soft_ptr->mass_scale, soft_ptr->impulse_scale);
        for (int lane = 0; lane < 4; ++lane) {
            const auto &g = velocity_geometry_[indices[lane]];
            auto &p = points_.hot[std::size_t(g.point_begin)];
            apply_geometry(g, g.ra[0], g.rb[0], g.normal * (normal[lane] - previous[lane]));
            p.normal_impulse = normal[lane];
            previous[lane] = p.tangent_impulse; mass[lane] = g.tangent_inv[0];
            limit[lane] = g.friction * normal[lane];
            speed[lane] = (solver_point_velocity(g, true, g.rb[0]) - solver_point_velocity(g, false, g.ra[0])).dot(g.tangent);
        }
        const auto tangent = solver_detail::friction_packet(previous, speed, mass, limit);
        for (int lane = 0; lane < 4; ++lane) {
            const auto &g = velocity_geometry_[indices[lane]];
            auto &p = points_.hot[std::size_t(g.point_begin)];
            apply_geometry(g, g.ra[0], g.rb[0], g.tangent * (tangent[lane] - previous[lane]));
            p.tangent_impulse = tangent[lane];
        }
    }
    // 4-lane SIMD packet for four independent 2-point contacts (e.g. box-box
    // faces in the same color wave). Solves each lane's 4-case 2x2 normal LCP,
    // then processes friction on point 0 and point 1 with SSE2 4-lane SIMD.
    void solve_velocity_packet_2pt(const std::array<std::size_t, 4> &indices) {
        if (config_.contact_hertz > 0) {
            for (int lane = 0; lane < 4; ++lane)
                solve_velocity(indices[lane]);
            return;
        }
        using solver_detail::Lanes;
        bool need_scalar_normal[4]{false, false, false, false};
        bool any_scalar_normal = false;
        for (int lane = 0; lane < 4; ++lane) {
            const auto &g = velocity_geometry_[indices[lane]];
            if (g.determinant <= 1e-8f) {
                need_scalar_normal[lane] = true;
                any_scalar_normal = true;
                continue;
            }
            auto *hot = points_.hot.data() + g.point_begin;
            const float a0 = hot[0].normal_impulse, a1 = hot[1].normal_impulse;
            const float vn0 =
                (solver_point_velocity(g, true, g.rb[0]) - solver_point_velocity(g, false, g.ra[0]))
                    .dot(g.normal);
            const float vn1 =
                (solver_point_velocity(g, true, g.rb[1]) - solver_point_velocity(g, false, g.ra[1]))
                    .dot(g.normal);
            const float t0 = hot[0].target - g.bias[0];
            const float t1 = hot[1].target - g.bias[1];
            const float d0 = (g.normal_mass[1] * (t0 - vn0) - g.k01 * (t1 - vn1)) * g.inv_determinant;
            const float d1 = (g.normal_mass[0] * (t1 - vn1) - g.k01 * (t0 - vn0)) * g.inv_determinant;
            float x0 = a0 + d0, x1 = a1 + d1;
            bool solved = (x0 >= 0.0f && x1 >= 0.0f);
            if (!solved) {
                const float b0 = (vn0 - t0) - (g.normal_mass[0] * a0 + g.k01 * a1);
                const float b1 = (vn1 - t1) - (g.k01 * a0 + g.normal_mass[1] * a1);
                x0 = -b0 * g.normal_inv[0];
                x1 = 0.0f;
                if (x0 >= 0.0f && g.k01 * x0 + b1 >= 0.0f) {
                    solved = true;
                } else {
                    x0 = 0.0f;
                    x1 = -b1 * g.normal_inv[1];
                    if (x1 >= 0.0f && g.k01 * x1 + b0 >= 0.0f) {
                        solved = true;
                    } else if (b0 >= 0.0f && b1 >= 0.0f) {
                        x0 = 0.0f;
                        x1 = 0.0f;
                        solved = true;
                    }
                }
            }
            if (solved) {
                hot[0].normal_impulse = x0;
                hot[1].normal_impulse = x1;
                apply_geometry(g, g.ra[0], g.rb[0], g.normal * (x0 - a0));
                apply_geometry(g, g.ra[1], g.rb[1], g.normal * (x1 - a1));
            } else {
                need_scalar_normal[lane] = true;
                any_scalar_normal = true;
            }
        }
        if (any_scalar_normal) {
            for (int lane = 0; lane < 4; ++lane)
                if (need_scalar_normal[lane])
                    solve_velocity(indices[lane]);
            // Still solve friction for lanes that completed the 2x2 block.
            for (int lane = 0; lane < 4; ++lane) {
                if (need_scalar_normal[lane])
                    continue;
                const auto &g = velocity_geometry_[indices[lane]];
                auto *hot = points_.hot.data() + g.point_begin;
                for (int k = 0; k < 2; ++k) {
                    auto &p = hot[k];
                    const Vec2 rv = solver_point_velocity(g, true, g.rb[k]) -
                                    solver_point_velocity(g, false, g.ra[k]);
                    const float prev = p.tangent_impulse;
                    const float lim = g.friction * p.normal_impulse;
                    p.tangent_impulse =
                        std::clamp(prev - rv.dot(g.tangent) * g.tangent_inv[k], -lim, lim);
                    apply_geometry(g, g.ra[k], g.rb[k], g.tangent * (p.tangent_impulse - prev));
                }
            }
            return;
        }
        Lanes previous{}, speed{}, mass{}, limit{};
        for (int k = 0; k < 2; ++k) {
            for (int lane = 0; lane < 4; ++lane) {
                const auto &g = velocity_geometry_[indices[lane]];
                const auto &p = points_.hot[std::size_t(g.point_begin + k)];
                previous[lane] = p.tangent_impulse;
                mass[lane] = g.tangent_inv[k];
                limit[lane] = g.friction * p.normal_impulse;
                speed[lane] = (solver_point_velocity(g, true, g.rb[k]) -
                               solver_point_velocity(g, false, g.ra[k]))
                                  .dot(g.tangent);
            }
            const auto tangent = solver_detail::friction_packet(previous, speed, mass, limit);
            for (int lane = 0; lane < 4; ++lane) {
                const auto &g = velocity_geometry_[indices[lane]];
                auto &p = points_.hot[std::size_t(g.point_begin + k)];
                apply_geometry(g, g.ra[k], g.rb[k], g.tangent * (tangent[lane] - previous[lane]));
                p.tangent_impulse = tangent[lane];
            }
        }
    }
    void guard_projection(Body &body, Transform before, float radius = -1,
                          const Body *ignore_obstacle = nullptr) {
        if (!config_.ccd.enabled || !body.is_dynamic() || obstacle_tree_.size() == 0)
            return;
        const auto after = body.transform;
        const float disp_sq = (after.position - before.position).length_squared();
        const float dtheta = std::abs(after.angle - before.angle);
        if (disp_sq < 1e-16f && dtheta < 1e-8f)
            return;
        if (radius >= 0) {
            // Cheap full-rotation envelope first. Most stack corrections are
            // far from static geometry; avoid rebuilding their fixture AABBs.
            // A hit here still goes through the tighter bounds and exact sweep.
            AABB sweep{{std::min(before.position.x, after.position.x) - radius,
                        std::min(before.position.y, after.position.y) - radius},
                       {std::max(before.position.x, after.position.x) + radius,
                        std::max(before.position.y, after.position.y) + radius}};
            if (!obstacle_near(sweep)) {
                ++step_statistics_.projection_fast_rejections;
                return;
            }
        }
        float fraction = 1;
        // Bound the full correction path, not just its endpoints. Every point
        // rotates by at most radius * angle; the endpoint AABB bounds radius
        // about the body pivot even for offset and compound fixtures.
        auto bounds = body_aabb(body);
        Vec2 reach{std::max(std::abs(bounds.min.x - after.position.x),
                            std::abs(bounds.max.x - after.position.x)),
                   std::max(std::abs(bounds.min.y - after.position.y),
                            std::abs(bounds.max.y - after.position.y))};
        // Rotation pivots on the centroid, so the envelope about the body
        // origin has to include the centroid offset.
        reach += Vec2{std::abs(body.local_center.x), std::abs(body.local_center.y)};
        float padding = reach.length() * std::min(2.0f, dtheta);
        auto delta = before.position - after.position;
        bounds.min -= Vec2{padding, padding};
        bounds.max += Vec2{padding, padding};
        bounds.min.x += std::min(0.0f, delta.x);
        bounds.min.y += std::min(0.0f, delta.y);
        bounds.max.x += std::max(0.0f, delta.x);
        bounds.max.y += std::max(0.0f, delta.y);
        for_each_obstacle(bounds, [&](Body &obstacle) {
            if (&obstacle == ignore_obstacle)
                return;
            ++step_statistics_.projection_candidates;
            visit_pair_views(body, obstacle, [&](const FixtureView &a, const FixtureView &b) {
                if (a.trigger || b.trigger || !allowed(a, b))
                    return;
                ++step_statistics_.projection_sweeps;
                if (ccd_detail::supported(*a.shape) && ccd_detail::supported(*b.shape)) {
                    ShapeSweep projection{before, after, a.local};
                    auto bt = fixture_transform_view(b);
                    auto initial = ccd_detail::separation(*a.shape, projection.at(0), *b.shape, bt);
                    // An already overlapping pair is outside sweep_shapes' contract.
                    // Permit depenetration, but never deepen overlap during projection.
                    if (initial.distance <= config_.ccd.tolerance) {
                        ShapeSweep fixed{obstacle.transform, obstacle.transform, b.local};
                        float depth = std::max(config_.ccd.tolerance, -initial.distance);
                        if (!ccd_detail::separated_during_sweep(*a.shape, projection, *b.shape, fixed,
                                                                initial.normal, depth))
                            fraction = 0;
                        return;
                    }
                }
                auto hit =
                    sweep_shapes(*a.shape, {before, after, a.local}, *b.shape,
                                 {obstacle.transform, obstacle.transform, b.local}, config_.ccd);
                if (hit)
                    fraction = std::min(fraction, hit->fraction);
            });
        });
        if (fraction < 1) {
            body.transform = {before.position + (after.position - before.position) * fraction,
                              before.angle + (after.angle - before.angle) * fraction};
            ++step_statistics_.position_clamps;
        }
    }
    void solve_position(Constraint &c, bool guard = true) {
        float ma = inv_mass(*c.a), mb = inv_mass(*c.b), ia = inv_inertia(*c.a),
              ib = inv_inertia(*c.b);
        if (ma + mb <= 0)
            return;
        const Body *ignore_a = c.b->type != BodyType::Dynamic ? c.b : nullptr;
        const Body *ignore_b = c.a->type != BodyType::Dynamic ? c.a : nullptr;
        Rot rot_a(c.a->transform.angle), rot_b(c.b->transform.angle);
        Vec2 center_a = c.a->center_of_mass(rot_a), center_b = c.b->center_of_mass(rot_b);
        for (int k = 0; k < c.count; ++k) {
            const auto p = points_.at(std::size_t(c.point_begin + k));
            const Vec2 normal = c.normal;
            // Lever arms are measured from the centroids, so the world contact
            // points have to be reconstructed from them.
            Vec2 ra = rotate(p.local_a, rot_a), rb = rotate(p.local_b, rot_b);
            float separation = (center_b + rb - center_a - ra).dot(normal);
            float correction =
                std::clamp(-separation - 0.001f, 0.0f, config_.max_position_correction);
            step_statistics_.max_penetration =
                std::max(step_statistics_.max_penetration, -separation);
            step_statistics_.max_correction = std::max(step_statistics_.max_correction, correction);
            if (correction == 0)
                continue;
            ++step_statistics_.position_corrections;
            auto before_a = c.a->transform, before_b = c.b->transform;
            float na = ra.cross(normal), nb = rb.cross(normal);
            const float relaxation = config_.solver_mode == SolverMode::PBD
                                         ? 1.0f
                                         : std::clamp(config_.position_relaxation, 0.0f, 1.0f);
            float impulse = correction * relaxation / (ma + mb + ia * na * na + ib * nb * nb);
            constexpr float kMaxAngularStep = 0.13962634f; // 8 degrees, matching Box2D.
            const float da = std::clamp(-na * impulse * ia, -kMaxAngularStep, kMaxAngularStep);
            const float db = std::clamp(nb * impulse * ib, -kMaxAngularStep, kMaxAngularStep);
            c.a->transform.position -= normal * (impulse * ma);
            c.b->transform.position += normal * (impulse * mb);
            if (da != 0.0f)
                c.a->rotate_by(da);
            if (db != 0.0f)
                c.b->rotate_by(db);
            if (guard) {
                if (ma > 0)
                    guard_projection(*c.a, before_a, c.projection_radius_a, ignore_a);
                if (mb > 0)
                    guard_projection(*c.b, before_b, c.projection_radius_b, ignore_b);
            }
            if (!config_.track_direct_field_writes) {
                if (c.a->is_dynamic())
                    engine_mutations_.mark(c.a->slot);
                if (c.b->is_dynamic())
                    engine_mutations_.mark(c.b->slot);
            }
            if (on_contact_diagnostic)
                on_contact_diagnostic({c.a, c.b, c.a->velocity, c.b->velocity, normal,
                                       -separation, before_a, before_b, c.a->transform,
                                       c.b->transform});
            if (k + 1 < c.count) {
                rot_a = Rot(c.a->transform.angle);
                rot_b = Rot(c.b->transform.angle);
                center_a = c.a->center_of_mass(rot_a);
                center_b = c.b->center_of_mass(rot_b);
            }
        }
    }
    // Static floors do not merge unrelated islands. Contacts and joints connect
    // dynamic bodies; an island sleeps only when every member is quiet.
    // Uses direct `body.slot` indexing (O(V + E), no pointer sorting or binary search).
    std::vector<Body *> island_bodies_, previous_island_bodies_;
    std::vector<std::pair<Body *, Body *>> island_edges_, previous_island_edges_;
    std::vector<std::size_t> island_parent_;
    std::vector<std::vector<Body *>> island_groups_;
    const std::vector<std::vector<Body *>> &islands() {
        island_bodies_.clear();
        island_edges_.clear();
        const std::size_t slots = bodies_.size();
        for (auto &b : bodies_)
            if (b->type == BodyType::Dynamic)
                island_bodies_.push_back(b.get());
        auto edge = [&](Body *a, Body *b) {
            if (a && b && a->type == BodyType::Dynamic && b->type == BodyType::Dynamic)
                island_edges_.emplace_back(a, b);
        };
        for (auto &c : constraints_)
            edge(c.a, c.b);
        for (auto &j : joints_)
            edge(j->a, j->b);
        if (island_bodies_ == previous_island_bodies_ && island_edges_ == previous_island_edges_)
            return island_groups_;
        previous_island_bodies_ = island_bodies_;
        previous_island_edges_ = island_edges_;
        island_parent_.resize(slots);
        for (Body *b : island_bodies_)
            island_parent_[b->slot] = b->slot;
        auto root = [&](std::size_t i) {
            while (island_parent_[i] != i) {
                island_parent_[i] = island_parent_[island_parent_[i]];
                i = island_parent_[i];
            }
            return i;
        };
        for (auto [a, b] : island_edges_)
            island_parent_[root(a->slot)] = root(b->slot);
        island_groups_.resize(slots);
        for (auto &g : island_groups_)
            g.clear();
        for (Body *b : island_bodies_)
            island_groups_[root(b->slot)].push_back(b);
        return island_groups_;
    }
    // Waking a body's neighbours is what keeps a settled island from being left
    // behind when the world changes underneath it: a body that gains or loses a
    // contact has to be re-solved. `wake_self` covers the callers whose own body
    // has to keep the sleep state it already had. Destroying a fixture is one:
    // Box2D's `b2Body::DestroyFixture` only destroys the contacts and calls
    // `ResetMassData()`, it does not touch the body's activity, and an engine
    // that tears a body's fixtures down as part of suspending it reads that
    // state back immediately afterwards.
    void wake_neighbors(Body &body, bool wake_self = true) {
        if (wake_self && body.type == BodyType::Dynamic)
            body.wake();
        // Only the far end of a constraint or joint is a neighbour; the body
        // itself is handled above, and only when the caller asked for it.
        auto wake = [&](Body *a, Body *b) {
            if (a != &body && b != &body)
                return;
            Body *other = a == &body ? b : a;
            if (other->type == BodyType::Dynamic)
                other->wake();
        };
        for (auto &c : constraints_)
            wake(c.a, c.b);
        for (auto &j : joints_)
            wake(j->a, j->b);
        // An island is solved as a unit, so waking a neighbour wakes the island
        // it belongs to -- except for a body the caller asked to leave alone.
        wake_connected(wake_self ? nullptr : &body);
    }
    void wake_connected(const Body *skip = nullptr) {
        for (auto &c : constraints_) {
            if (c.a->type == BodyType::Kinematic &&
                (c.a->velocity.length_squared() > 0 || c.a->angular_velocity != 0) &&
                c.b->sleeping && c.b != skip)
                c.b->wake();
            if (c.b->type == BodyType::Kinematic &&
                (c.b->velocity.length_squared() > 0 || c.b->angular_velocity != 0) &&
                c.a->sleeping && c.a != skip)
                c.a->wake();
        }
        for (auto &group : islands()) {
            bool awake = false;
            for (auto *b : group)
                awake |= !b->sleeping;
            if (awake)
                for (auto *b : group)
                    if (b->sleeping && b != skip)
                        b->wake();
        }
    }
    bool all_sleeping_{false};
    bool any_dynamic_awake_this_step_{true};
    std::size_t sleep_body_count_{std::size_t(-1)};
    std::size_t sleep_constraint_count_{std::size_t(-1)};
    std::size_t sleep_joint_count_{std::size_t(-1)};
    std::size_t cached_sleep_groups_{0};
    void update_sleep() {
        if (all_sleeping_ && !any_dynamic_awake_this_step_ && active_constraints_.empty() &&
            dirty_bodies_.empty() && bodies_.size() == sleep_body_count_ &&
            constraints_.size() == sleep_constraint_count_ &&
            joints_.size() == sleep_joint_count_) {
            step_statistics_.sleep_groups = cached_sleep_groups_;
            return;
        }
        for (auto &group : islands()) {
            if (group.empty())
                continue;
            ++step_statistics_.sleep_groups;
            bool all_already_asleep = true;
            for (auto *b : group) {
                if (!b->sleeping || b->sleep_counter <= 30) {
                    all_already_asleep = false;
                    break;
                }
            }
            if (all_already_asleep)
                continue;
            bool quiet = true;
            int counter = 31;
            for (auto *b : group) {
                step_statistics_.max_speed =
                    std::max(step_statistics_.max_speed, b->velocity.length());
                step_statistics_.max_angular_speed =
                    std::max(step_statistics_.max_angular_speed, std::abs(b->angular_velocity));
                quiet &=
                    b->velocity.length_squared() < 0.0025f && std::abs(b->angular_velocity) < 0.05f;
                counter = std::min(counter, b->sleep_counter);
            }
            step_statistics_.moving_groups += !quiet;
            step_statistics_.settling_groups += quiet && counter < 31;
            for (auto *b : group) {
                b->sleep_counter = quiet ? counter + 1 : 0;
                if (b->sleep_counter > 30) {
                    const bool was_awake = !b->sleeping;
                    b->sleeping = true;
                    b->velocity = {};
                    b->angular_velocity = 0;
                    if (was_awake && !config_.track_direct_field_writes)
                        engine_mutations_.mark(b->slot);
                }
                step_statistics_.awake_bodies += !b->sleeping;
            }
        }
        cached_sleep_groups_ = step_statistics_.sleep_groups;
        all_sleeping_ = (step_statistics_.awake_bodies == 0);
        sleep_body_count_ = bodies_.size();
        sleep_constraint_count_ = constraints_.size();
        sleep_joint_count_ = joints_.size();
    }
