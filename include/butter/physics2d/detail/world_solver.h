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
        bool iterative = false;
        for (auto &island : solver_islands_) {
            // Keep multiple windows consistent with the adaptive substep solver.
            island.direct_chain = config_.direct_chain_solver && config_.substeps == 1 &&
                                  iters > 0 && solve_hinge_chain(island);
            iterative |= !island.direct_chain && island.joint_begin != island.joint_end;
        }
        const bool buffered = iterative && !has_non_hinge && config_.buffered_velocities;
        if (buffered) begin_joint_velocity_buffer();
        for (const SolverIsland &island : solver_islands_) {
            if (island.direct_chain || island.joint_begin == island.joint_end) continue;
            for (int iteration = 0; iteration < iters; ++iteration)
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    const std::size_t ji = island_joints_[k];
                    auto &joint = *joints_[ji];
                    if (buffered)
                        solve_hinge_buffered(prepared_hinges_[ji], dt, inv_dt);
                    else if (joint.kind == JointKind::Hinge)
                        solve_hinge_direct(prepared_hinges_[ji], dt, inv_dt);
                    else if (joint.spring_stiffness <= 0 || iteration == 0)
                        joint.solve(dt);
                }
        }
        if (buffered) end_velocity_buffer();
        step_statistics_.velocity_ms += milliseconds(start);
    }
    // Islands of mutually touching awake bodies. Two islands share no body, so
    // solving them one after another in any order is equivalent to one global
    // Gauss-Seidel sweep: the result is unchanged, while the work becomes
    // contiguous and an island with nothing awake in it is skipped outright.
    struct SolverIsland {
        std::size_t constraint_begin{}, constraint_end{};
        std::size_t joint_begin{}, joint_end{};
        std::size_t body_begin{}, body_end{};
        bool direct_stack{}, direct_chain{};
    };
    // Negative roots store component sizes. The solver and sleep passes use
    // this scratch at different times; neither retains a parent after grouping.
    std::vector<std::int64_t> island_parents_;
    std::size_t island_root(std::size_t slot) {
        while (island_parents_[slot] >= 0) {
            const auto parent = static_cast<std::size_t>(island_parents_[slot]);
            if (island_parents_[parent] >= 0)
                island_parents_[slot] = island_parents_[parent];
            slot = static_cast<std::size_t>(island_parents_[slot]);
        }
        return slot;
    }
    void join_islands(std::size_t a, std::size_t b) {
        a = island_root(a);
        b = island_root(b);
        if (a == b)
            return;
        if (island_parents_[a] > island_parents_[b])
            std::swap(a, b);
        island_parents_[a] += island_parents_[b];
        island_parents_[b] = static_cast<std::int64_t>(a);
    }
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
                                         std::size_t(c.a->is_dynamic()) + 2 * std::size_t(c.b->is_dynamic()) +
                                         (config_.graph_colored_simd ? 4 * std::size_t(c.count) : 0)});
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
        island_parents_.assign(slots, -1);
        // Union first, then label: the roots handed out during the union pass
        // are not final until every edge has been processed. Only awake dynamic
        // bodies join islands: a static or kinematic body taken no velocity from
        // the solver, so merging through one (a shared floor, say) would collapse
        // the whole world into a single island for no reason.
        for (std::size_t k = 0; k < constraint_count; ++k) {
            const Constraint &c = constraints_[active_constraints_[k]];
            if (c.a->is_dynamic() && c.b->is_dynamic())
                join_islands(c.a->slot, c.b->slot);
        }
        for (const auto &joint : joints_) {
            if (!joint->a || !joint->b)
                continue;
            if (joint->a->is_dynamic() && joint->b->is_dynamic())
                join_islands(joint->a->slot, joint->b->slot);
        }
        // Label every item by an awake dynamic endpoint. `active_constraints_`
        // only holds pairs with one, so this is always defined.
        auto island_slot = [](const Body &a, const Body &b) {
            return a.is_dynamic() ? a.slot : b.slot;
        };
        island_root_.resize(constraint_count + joint_count);
        for (std::size_t k = 0; k < constraint_count; ++k) {
            const Constraint &c = constraints_[active_constraints_[k]];
            island_root_[k] = island_root(island_slot(*c.a, *c.b));
        }
        for (std::size_t k = 0; k < joint_count; ++k) {
            const auto &joint = *joints_[k];
            island_root_[constraint_count + k] =
                joint.a && joint.b ? island_root(island_slot(*joint.a, *joint.b)) : 0;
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
        colors_valid_ = false;
    }
    // Greedy bitmask graph coloring of active constraints. Constraints sharing
    // a color share no writable dynamic body, so each color wave can execute in
    // SIMD packets (both 1-point and 2-point contacts) and/or across
    // worker threads without locks.
    static constexpr int kMaxColors = 32;
    // Geometry is immutable for one velocity pass. Store its coefficients by
    // field across packet lanes. A packet owns its impulses until the pass ends.
    static constexpr unsigned packet_width = solver_detail::packet_width;
    struct PacketVectors {
        solver_detail::Lanes x{}, y{};
        void set(unsigned lane, Vec2 v) { x[lane] = v.x; y[lane] = v.y; }
        Vec2 get(unsigned lane) const { return {x[lane], y[lane]}; }
    };
    struct PacketEndpoint {
        std::array<std::uint32_t, packet_width> slots{};
        solver_detail::Lanes inv_mass{}, inv_inertia{};
        PacketVectors arms[2];
    };
    struct PacketMotion {
        PacketVectors linear;
        solver_detail::Lanes angular;
    };
    struct PackedContacts {
        std::array<std::size_t, packet_width> indices{};
        std::array<int, packet_width> first{};
        PacketEndpoint a, b;
        PacketVectors normal, tangent;
        solver_detail::Lanes friction;
        solver_detail::NormalBlock block;
        solver_detail::Lanes target[2], tangent_inv[2], bias;
        solver_detail::Lanes normal_impulse[2]{}, tangent_impulse[2]{};
        std::array<std::uint16_t, packet_width> friction16{};
        unsigned second_points{};
        bool fixed{}, scalar{};
    };
    std::vector<PackedContacts> packets_;
    struct ColorWave {
        std::size_t one_begin{}, one_end{};
        std::size_t two_begin{}, two_end{};
        std::size_t first_packet{}, one_stop{}, two_start{};
        bool mixed() const { return one_stop != one_end; }
    };
    std::vector<std::uint32_t> body_color_mask_;
    std::vector<ColorWave> color_waves_;
    std::vector<std::size_t> color_constraints_;
    std::vector<std::size_t> color_overflow_;
    struct OrderedEdge {
        std::uint32_t a, b;
        std::size_t previous_a, previous_b;
        std::size_t wave() const { return std::max(previous_a, previous_b); }
    };
    std::vector<OrderedEdge> ordered_edges_;
    std::vector<std::size_t> next_body_wave_;
    std::array<std::vector<std::size_t>, kMaxColors> color_buckets_one_, color_buckets_two_;
    std::size_t packet_count_{}, mixed_count_{};
    bool colors_valid_{false};
    void build_constraint_colors(const std::vector<std::size_t> &order) {
        color_waves_.clear();
        color_constraints_.clear();
        color_overflow_.clear();
        const std::size_t slots = bodies_.size();
        if (active_constraints_.empty() || slots == 0) {
            colors_valid_ = true;
            return;
        }
        // For a single rigid step, preserve the sequential order at *each
        // writable body*. Disjoint contacts can share a wave even within one
        // island. Ignoring read-only endpoints keeps a shared floor parallel.
        if (config_.substeps <= 1 && config_.contact_hertz <= 0) {
            // Reuse the exact prefix of endpoint dependencies. Manifold widths
            // and dense constraint indices may change without moving an edge.
            // Undo the old suffix before resizing the slot table (body removal).
            constexpr auto fixed = std::numeric_limits<std::uint32_t>::max();
            auto endpoint = [&](const Body &body) { return body.is_dynamic() ? body.slot : fixed; };
            std::size_t prefix = 0;
            for (; prefix < std::min(order.size(), ordered_edges_.size()); ++prefix) {
                const auto &c = constraints_[order[prefix]];
                const auto &e = ordered_edges_[prefix];
                if (e.a != endpoint(*c.a) || e.b != endpoint(*c.b)) break;
            }
            step_statistics_.color_edges_reused += prefix;
            for (std::size_t i = ordered_edges_.size(); i > prefix; --i) {
                const auto &e = ordered_edges_[i-1];
                if (e.a != fixed) next_body_wave_[e.a] = e.previous_a;
                if (e.b != fixed) next_body_wave_[e.b] = e.previous_b;
            }
            next_body_wave_.resize(slots, 0);
            ordered_edges_.resize(order.size());
            for (std::size_t i = 0; i < order.size(); ++i) {
                const auto &c = constraints_[order[i]];
                auto &e = ordered_edges_[i];
                if (i >= prefix) {
                    const auto a = endpoint(*c.a), b = endpoint(*c.b);
                    e = {a, b, a == fixed ? 0 : next_body_wave_[a], b == fixed ? 0 : next_body_wave_[b]};
                    const auto next = e.wave() + 1;
                    if (a != fixed) next_body_wave_[a] = next;
                    if (b != fixed) next_body_wave_[b] = next;
                }
                const auto wave = e.wave();
                if (color_waves_.size() <= wave) color_waves_.resize(wave + 1);
                auto &w = color_waves_[wave];
                if (c.count == 2) ++w.two_end;
                else ++w.one_end;
            }
            std::size_t offset = 0;
            std::size_t packets = 0, scalar_waves = 0;
            for (auto &w : color_waves_) {
                const auto width = w.one_end + w.two_end;
                packets += width / packet_width;
                scalar_waves += width < packet_width;
                w.one_begin = offset;
                w.two_begin = offset + w.one_end;
                offset = w.two_begin + w.two_end;
                w.one_end = w.one_begin;
                w.two_end = w.two_begin;
            }
            // For a long dependency chain, a handful of SIMD lanes cannot
            // amortize visiting every scalar-only wave on every iteration.
            if (packets && (config_.parallel_for || scalar_waves <= packet_width * packets)) {
                color_constraints_.resize(order.size());
                for (std::size_t i = 0; i < order.size(); ++i) {
                    auto &w = color_waves_[ordered_edges_[i].wave()];
                    const auto ci = order[i];
                    auto &cursor = constraints_[ci].count == 2 ? w.two_end : w.one_end;
                    color_constraints_[cursor++] = ci;
                }
            } else {
                color_waves_.clear();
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
        for (std::size_t ci : order) {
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
        color_constraints_.reserve(order.size());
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
    std::vector<double> priority_scores_;
    std::vector<std::size_t> velocity_order_, saved_island_visits_;
    const std::vector<std::size_t> &velocity_order() {
        if (!config_.prioritize_contacts) return island_constraints_;
        velocity_order_ = island_constraints_;
        priority_scores_.resize(constraints_.size());
        for (auto ci : velocity_order_) {
            const auto &g = velocity_geometry_[ci];
            float speed = 0;
            for (int k = 0; k < g.count; ++k)
                speed = std::max(speed, std::abs(relative_speed(g, k, g.normal)));
            // An immovable endpoint contributes no finite mass to the product.
            const double mass_a = g.inv_mass_a > 0 ? g.a->mass : 1;
            const double mass_b = g.inv_mass_b > 0 ? g.b->mass : 1;
            priority_scores_[ci] = mass_a * mass_b *
                (1.0 + 10.0 * std::max(0.0f, constraints_[ci].contact.penetration) + speed);
        }
        for (const auto &island : solver_islands_) {
            std::sort(velocity_order_.begin() + island.constraint_begin,
                      velocity_order_.begin() + island.constraint_end, [&](auto a, auto b) {
                if (priority_scores_[a] == priority_scores_[b]) return a < b;
                return priority_scores_[a] > priority_scores_[b];
            });
        }
        return velocity_order_;
    }
    // Test the normal and friction complementarity conditions *after* a full
    // sweep, using the current shared body velocities. Sliding at the Coulomb
    // limit and separating from a zero-impulse normal are valid solutions.
    bool contact_converged(std::size_t index, const PackedContacts *packet = nullptr, unsigned lane = 0) const {
        const float tolerance = config_.velocity_tolerance;
        const auto &g = velocity_geometry_[index];
        for (int k = 0; k < g.count; ++k) {
            const auto &hot = points_.hot[std::size_t(g.point_begin + k)];
            const float normal = packet ? packet->normal_impulse[k][lane] : hot.normal_impulse;
            const float tangent = packet ? packet->tangent_impulse[k][lane] : hot.tangent_impulse;
            const float error = relative_speed(g, k, g.normal) - hot.target + g.bias[k];
            if (error < -tolerance || (normal > 0 && error > tolerance)) return false;
            const float limit = normal * g.friction;
            if (std::abs(tangent) > limit) return false;
            const float slip = relative_speed(g, k, g.tangent);
            if ((slip > tolerance && tangent > -limit) || (slip < -tolerance && tangent < limit)) return false;
        }
        return true;
    }
    bool contacts_converged(const std::size_t *indices, std::size_t count) const {
        for (std::size_t i = 0; i < count; ++i)
            if (!contact_converged(indices[i])) return false;
        return true;
    }
    bool packet_converged(const PackedContacts &p) const {
        for (unsigned lane = 0; lane < packet_width; ++lane)
            if (!contact_converged(p.indices[lane], p.scalar ? nullptr : &p, lane)) return false;
        return true;
    }
    bool colored_contacts_converged() const {
        for (const auto &p : packets_)
            if (!packet_converged(p)) return false;
        for (const auto &w : color_waves_) {
            const auto one_tail = w.one_stop - (w.one_stop - w.one_begin) % 4;
            const auto two_tail = w.two_end - (w.two_end - w.two_start) % 4;
            for (auto k = one_tail; k < w.one_stop; ++k)
                if (!contact_converged(color_constraints_[k])) return false;
            for (auto k = two_tail; k < w.two_end; ++k)
                if (!contact_converged(color_constraints_[k])) return false;
        }
        return contacts_converged(color_overflow_.data(), color_overflow_.size());
    }
    void apply_island_warm_start(const SolverIsland &island) {
        for (auto k = island.constraint_begin; k < island.constraint_end; ++k)
            warm_start_contact(island_constraints_[k]);
    }

    struct CompactPoint1 {
        std::uint32_t slot_a{}, slot_b{};
        float nx{}, ny{};
        float rax{}, ray{}, rbx{}, rby{};
        float ma{}, ia{}, mb{}, ib{};
        float normal_inv{}, tangent_inv{};
        float target{}, bias{}, friction{};
        float normal_impulse{}, tangent_impulse{};
        std::uint32_t point_index{};
        std::uint32_t flags{}; // bit 0: movable_a, bit 1: movable_b
    };
    std::vector<CompactPoint1> compact_points_;

    void solve_compact_island_1pt(const SolverIsland &island, const std::vector<std::size_t> &order,
                                  int iters, bool adaptive_tol, std::size_t island_index) {
        const std::size_t count = island.constraint_end - island.constraint_begin;
        compact_points_.resize(count);
        for (std::size_t k = 0; k < count; ++k) {
            const auto &g = velocity_geometry_[order[island.constraint_begin + k]];
            const auto &hp = points_.hot[std::size_t(g.point_begin)];
            auto &cp = compact_points_[k];
            cp.slot_a = g.slot_a;
            cp.slot_b = g.slot_b;
            cp.nx = g.normal.x;
            cp.ny = g.normal.y;
            cp.rax = g.ra[0].x;
            cp.ray = g.ra[0].y;
            cp.rbx = g.rb[0].x;
            cp.rby = g.rb[0].y;
            cp.ma = g.inv_mass_a;
            cp.ia = g.inv_inertia_a;
            cp.mb = g.inv_mass_b;
            cp.ib = g.inv_inertia_b;
            cp.normal_inv = g.normal_inv[0];
            cp.tangent_inv = g.tangent_inv[0];
            cp.target = hp.target;
            cp.bias = g.bias[0];
            cp.friction = g.friction;
            cp.normal_impulse = hp.normal_impulse;
            cp.tangent_impulse = hp.tangent_impulse;
            cp.point_index = std::uint32_t(g.point_begin);
            cp.flags = (g.inv_mass_a > 0.0f ? 1u : 0u) | (g.inv_mass_b > 0.0f ? 2u : 0u);
        }
        auto *bodies = solver_bodies_.data();
        auto *pts = compact_points_.data();
        const float tol = config_.velocity_tolerance;
        for (int iteration = 0; iteration < iters; ++iteration) {
            for (std::size_t k = 0; k < count; ++k) {
                auto &p = pts[k];
                auto &sa = bodies[p.slot_a];
                auto &sb = bodies[p.slot_b];
                const float nx = p.nx, ny = p.ny;
                const float rax = p.rax, ray = p.ray, rbx = p.rbx, rby = p.rby;
                const float rvx = (sb.velocity.x - sb.angular_velocity * rby) -
                                  (sa.velocity.x - sa.angular_velocity * ray);
                const float rvy = (sb.velocity.y + sb.angular_velocity * rbx) -
                                  (sa.velocity.y + sa.angular_velocity * rax);
                const float old_n = p.normal_impulse;
                const float new_n = std::max(0.0f, old_n + (p.target - (rvx * nx + rvy * ny) - p.bias) * p.normal_inv);
                p.normal_impulse = new_n;
                if (new_n == 0.0f && old_n == 0.0f && p.tangent_impulse == 0.0f)
                    continue;
                const float dn = new_n - old_n;
                if (dn != 0.0f) {
                    const float ix = nx * dn, iy = ny * dn;
                    if (p.flags & 1u) {
                        sa.velocity.x -= ix * p.ma;
                        sa.velocity.y -= iy * p.ma;
                        sa.angular_velocity -= (rax * iy - ray * ix) * p.ia;
                    }
                    if (p.flags & 2u) {
                        sb.velocity.x += ix * p.mb;
                        sb.velocity.y += iy * p.mb;
                        sb.angular_velocity += (rbx * iy - rby * ix) * p.ib;
                    }
                }
                const float tx = -ny, ty = nx;
                const float rvx2 = (sb.velocity.x - sb.angular_velocity * rby) -
                                   (sa.velocity.x - sa.angular_velocity * ray);
                const float rvy2 = (sb.velocity.y + sb.angular_velocity * rbx) -
                                   (sa.velocity.y + sa.angular_velocity * rax);
                const float old_t = p.tangent_impulse;
                const float limit = p.friction * new_n;
                const float new_t = std::clamp(old_t - (rvx2 * tx + rvy2 * ty) * p.tangent_inv, -limit, limit);
                p.tangent_impulse = new_t;
                const float dt_imp = new_t - old_t;
                if (dt_imp != 0.0f) {
                    const float ix = tx * dt_imp, iy = ty * dt_imp;
                    if (p.flags & 1u) {
                        sa.velocity.x -= ix * p.ma;
                        sa.velocity.y -= iy * p.ma;
                        sa.angular_velocity -= (rax * iy - ray * ix) * p.ia;
                    }
                    if (p.flags & 2u) {
                        sb.velocity.x += ix * p.mb;
                        sb.velocity.y += iy * p.mb;
                        sb.angular_velocity += (rbx * iy - rby * ix) * p.ib;
                    }
                }
            }
            if (adaptive_tol && iteration % 2 == 0 && iteration + 1 < iters) {
                bool ok = true;
                for (std::size_t k = 0; k < count; ++k) {
                    const auto &p = pts[k];
                    const auto &sa = bodies[p.slot_a];
                    const auto &sb = bodies[p.slot_b];
                    const float nx = p.nx, ny = p.ny;
                    const float tx = -ny, ty = nx;
                    const float rvx = (sb.velocity.x - sb.angular_velocity * p.rby) -
                                      (sa.velocity.x - sa.angular_velocity * p.ray);
                    const float rvy = (sb.velocity.y + sb.angular_velocity * p.rbx) -
                                      (sa.velocity.y + sa.angular_velocity * p.rax);
                    const float vn = rvx * nx + rvy * ny;
                    const float vt = rvx * tx + rvy * ty;
                    const float err = vn - p.target + p.bias;
                    if (err < -tol || (p.normal_impulse > 0.0f && err > tol)) { ok = false; break; }
                    const float lim = p.normal_impulse * p.friction;
                    if (std::abs(p.tangent_impulse) > lim ||
                        (vt > tol && p.tangent_impulse > -lim) ||
                        (vt < -tol && p.tangent_impulse < lim)) { ok = false; break; }
                }
                if (ok) {
                    saved_island_visits_[island_index] = count * std::size_t(iters - iteration - 1);
                    break;
                }
            }
        }
        for (std::size_t k = 0; k < count; ++k) {
            auto &hp = points_.hot[pts[k].point_index];
            hp.normal_impulse = pts[k].normal_impulse;
            hp.tangent_impulse = pts[k].tangent_impulse;
        }
    }

    enum class VelocityPass { Initial, Substep, PostIntegration, Relaxation };
    void solve_velocities(float dt, VelocityPass pass, int iteration_override = 0) {
        const bool use_bias = pass == VelocityPass::Initial || pass == VelocityPass::Substep;
        const bool post_integration = pass == VelocityPass::PostIntegration;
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
        const auto direct = pass == VelocityPass::Initial ? prepare_rigid_stacks(iters) : 0;
        if (direct && direct == active_constraints_.size() && (!config_.interleave_joints || joints_.empty())) {
            step_statistics_.contact_visits += direct;
            step_statistics_.velocity_ms += milliseconds(start);
            return;
        }
        if (config_.interleave_joints && !joints_.empty())
            prepare_hinge_velocities();
        const float inv_dt = dt > 0.0f ? 1.0f / dt : 0.0f;
        begin_velocity_buffer();
        const auto &order = velocity_order();
        const bool adaptive = config_.velocity_tolerance > 0 && config_.contact_hertz <= 0 &&
                              config_.contact_stiffness <= 0 && iters > 1;
        if (adaptive) saved_island_visits_.assign(solver_islands_.size(), 0);
        auto check_residual = [&](int iteration) {
            return adaptive && iteration % 2 == 0 && iteration + 1 < iters;
        };
        auto compact_sweep = [&](int iteration) {
            return config_.compact_packet_friction && iteration > 0 && iteration + 1 < iters &&
                   !check_residual(iteration);
        };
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
            if ((direct && solver_islands_[index].direct_stack) || !island_active_in_pass(index))
                return;
            const auto &island = solver_islands_[index];
            const std::size_t island_len = island.constraint_end - island.constraint_begin;
            // Compact contiguous 1-point solver for circle piles and single-point islands.
            // Serial-only check avoids shared compact_points_ races under parallel_for.
            if (!config_.parallel_for && velocity_buffer_active_ && !soft_bias_ &&
                island.joint_begin == island.joint_end && island_len >= 4) {
                bool all_one_pt = true;
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                    const auto &g = velocity_geometry_[order[k]];
                    if (g.count != 1 || !g.movable) {
                        all_one_pt = false;
                        break;
                    }
                }
                if (all_one_pt) {
                    solve_compact_island_1pt(island, order, iters, adaptive, index);
                    return;
                }
            }
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                    const auto ci = order[k];
                    const auto &g = velocity_geometry_[ci];
                    if (velocity_buffer_active_ && !soft_bias_ && g.count == 1 &&
                        g.inv_mass_a > 0 && g.inv_mass_b > 0)
                        solve_dynamic_point(g);
                    else
                        solve_velocity(ci);
                }
                if (check_residual(iteration) && island.joint_begin == island.joint_end &&
                    contacts_converged(order.data() + island.constraint_begin,
                                       island.constraint_end - island.constraint_begin)) {
                    saved_island_visits_[index] = (island.constraint_end - island.constraint_begin) *
                                                 std::size_t(iters - iteration - 1);
                    break;
                }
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
        const bool colored = config_.graph_colored_simd && velocity_buffer_active_ &&
                             !(config_.interleave_joints && !joints_.empty()) &&
                             !active_constraints_.empty();
        if (colored) step_statistics_.colored_contact_visits += order.size();
        if (colored && (!colors_valid_ || config_.prioritize_contacts)) {
            const auto group_start = detail_clock();
            build_constraint_colors(order);
            packet_count_ = mixed_count_ = 0;
            for (auto &w : color_waves_) {
                w.first_packet = packet_count_;
                const auto ones = w.one_end - w.one_begin, twos = w.two_end - w.two_begin;
                // Tails meet at the boundary between the two contiguous ranges.
                // A mixed packet consumes only lanes otherwise solved scalar.
                w.one_stop = w.one_end;
                w.two_start = w.two_begin;
                if (config_.contact_hertz <= 0 && ones % packet_width + twos % packet_width >= packet_width) {
                    w.one_stop -= ones % packet_width;
                    w.two_start += packet_width - ones % packet_width;
                    ++mixed_count_;
                }
                packet_count_ += ones / packet_width + twos / packet_width + w.mixed();
            }
            ++step_statistics_.color_builds;
            step_statistics_.color_build_ms += milliseconds(group_start);
        }
        if (colored && !color_waves_.empty()) {
            step_statistics_.color_waves = color_waves_.size();
            step_statistics_.mixed_packets += mixed_count_;
            const auto pack_start = detail_clock();
            packets_.resize(packet_count_);
            for (const auto &w : color_waves_) {
                auto next = w.first_packet;
                for (auto k = w.one_begin; k + packet_width <= w.one_stop; k += packet_width)
                    pack_contacts(packets_[next++], color_constraints_.data()+k, 1);
                if (w.mixed())
                    pack_contacts(packets_[next++], color_constraints_.data()+w.one_stop, 0);
                for (auto k = w.two_start; k + packet_width <= w.two_end; k += packet_width)
                    pack_contacts(packets_[next++], color_constraints_.data()+k, 2);
            }
            step_statistics_.packet_prepare_ms += milliseconds(pack_start);
            // Parallel chunks end on packet boundaries. Scalar tails are
            // independent of every other lane in their color.
            auto run_range = [&](std::size_t begin, std::size_t end, std::size_t first,
                                 int count, bool compact) {
                auto run = [&](std::size_t lo, std::size_t hi) {
                    auto k = lo;
                    for (; k + packet_width <= hi; k += packet_width)
                        solve_packet(packets_[first + (k-begin)/packet_width], count, compact);
                    for (; k < hi; ++k) solve_velocity(color_constraints_[k]);
                };
                if (config_.parallel_for && end - begin >= 64) {
                    constexpr std::size_t chunk = 16;
                    config_.parallel_for((end-begin+chunk-1)/chunk, [&](std::size_t index) {
                        const auto lo = begin + index * chunk;
                        run(lo, std::min(end, lo + chunk));
                    });
                } else run(begin, end);
            };
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (const auto &w : color_waves_) {
                    auto next = w.first_packet + (w.one_stop-w.one_begin)/packet_width;
                    const bool compact = compact_sweep(iteration);
                    run_range(w.one_begin, w.one_stop, w.first_packet, 1, compact);
                    if (w.mixed()) solve_packet(packets_[next++], 0, compact);
                    run_range(w.two_start, w.two_end, next, 2, compact);
                }
                for (auto ci : color_overflow_) solve_velocity(ci);
                if (check_residual(iteration) && joints_.empty() &&
                    colored_contacts_converged()) {
                    step_statistics_.velocity_constraint_visits_saved += order.size() * std::size_t(iters - iteration - 1);
                    break;
                }
            }
            for (const auto &p : packets_) unpack_contacts(p);
            step_statistics_.simd_packets += packet_count_;
        } else if (config_.simd_contacts && velocity_buffer_active_) {
            std::size_t i = 0;
            while (i < solver_islands_.size()) {
                std::array<std::size_t, packet_width> indices{};
                bool packet = i + packet_width <= solver_islands_.size();
                int count = 0;
                for (std::size_t lane = 0; packet && lane < packet_width; ++lane) {
                    const auto &island = solver_islands_[i + lane];
                    packet = island.constraint_end == island.constraint_begin + 1 &&
                             island.joint_begin == island.joint_end;
                    if (packet) {
                        indices[lane] = order[island.constraint_begin];
                        const int points = velocity_geometry_[indices[lane]].count;
                        if (!lane) count = points;
                        packet = count == points;
                    }
                }
                if (packet) {
                    PackedContacts data;
                    pack_contacts(data, indices.data(), count);
                    for (int iteration = 0; iteration < iters; ++iteration) {
                        solve_packet(data, count, compact_sweep(iteration));
                        if (check_residual(iteration) && packet_converged(data)) {
                            step_statistics_.velocity_constraint_visits_saved += packet_width * std::size_t(iters - iteration - 1);
                            break;
                        }
                    }
                    unpack_contacts(data);
                    ++step_statistics_.simd_packets;
                    i += packet_width;
                } else solve_island(i++);
            }
        } else if (config_.parallel_for && velocity_buffer_active_ && solver_islands_.size() > 1)
            config_.parallel_for(solver_islands_.size(), solve_island);
        else
            for (std::size_t i = 0; i < solver_islands_.size(); ++i)
                solve_island(i);
        if (adaptive)
            for (auto saved : saved_island_visits_) step_statistics_.velocity_constraint_visits_saved += saved;
        const std::size_t total_saved_this_pass = [&]() -> std::size_t {
            if (!adaptive) return 0;
            std::size_t s = 0;
            for (auto v : saved_island_visits_) s += v;
            return s;
        }();
        const std::size_t planned_visits = (order.size() - direct) * std::size_t(iters) + direct;
        step_statistics_.contact_visits +=
            planned_visits > total_saved_this_pass ? planned_visits - total_saved_this_pass : 0;
        step_statistics_.iteration_count += std::size_t(iters);
        // Later contacts in a rigid substep may push a previously solved
        // support back into a wall. Restore just those closing velocities
        // before CCD advances the next window on the same manifolds.
        if (use_bias && config_.single_detect && config_.substeps > 1 &&
            config_.ccd.enabled && config_.contact_hertz <= 0) {
            for (auto ci : order) {
                const auto &c = constraints_[ci];
                if (!c.event_contact || (c.a->type != BodyType::Static && c.b->type != BodyType::Static))
                    continue;
                const auto &g = velocity_geometry_[ci];
                for (int k = 0; k < c.count; ++k) {
                    if (relative_speed(g, k, c.normal) + g.bias[k] >= 0) continue;
                    solve_velocity(ci);
                    break;
                }
            }
        }
        end_velocity_buffer();
        step_statistics_.velocity_ms += milliseconds(start);
    }
    void solve_velocities_subset(const std::vector<std::size_t> &island_indices, float dt,
                                 bool use_bias = true, bool post_integration = false,
                                 int iteration_override = 0) {
        if (island_indices.empty()) return;
        auto start = detail_clock();
        const int iters = iteration_override > 0 ? iteration_override : config_.solver_iterations;
        soft_bias_ = use_bias && config_.contact_hertz > 0;
        softness_ = soft_bias_ ? ContactSoftness::make(config_.contact_hertz, config_.contact_damping_ratio, dt)
                               : ContactSoftness{};
        static_softness_ = soft_bias_
                               ? ContactSoftness::make(2.0f * config_.contact_hertz,
                                                       config_.contact_damping_ratio, dt)
                               : ContactSoftness{};
        build_velocity_geometry_subset(island_indices, dt);
        if (config_.interleave_joints && !joints_.empty())
            prepare_hinge_velocities();
        const float inv_dt = dt > 0.0f ? 1.0f / dt : 0.0f;
        begin_velocity_buffer();
        const auto &order = velocity_order();
        const bool adaptive_tol = config_.velocity_tolerance > 0 && config_.contact_hertz <= 0 &&
                                  config_.contact_stiffness <= 0 && iters > 1;
        if (adaptive_tol) saved_island_visits_.assign(solver_islands_.size(), 0);
        auto check_residual = [&](int iteration) {
            return adaptive_tol && iteration % 2 == 0 && iteration + 1 < iters;
        };
        std::size_t subset_constraints = 0;
        for (std::size_t idx : island_indices)
            subset_constraints +=
                solver_islands_[idx].constraint_end - solver_islands_[idx].constraint_begin;
        auto solve_one = [&](std::size_t pos) {
            const std::size_t index = island_indices[pos];
            const auto &island = solver_islands_[index];
            for (int iteration = 0; iteration < iters; ++iteration) {
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                    solve_velocity(order[k]);
                if (check_residual(iteration) && island.joint_begin == island.joint_end &&
                    contacts_converged(order.data() + island.constraint_begin,
                                       island.constraint_end - island.constraint_begin)) {
                    saved_island_visits_[index] =
                        (island.constraint_end - island.constraint_begin) *
                        std::size_t(iters - iteration - 1);
                    break;
                }
                if (!config_.interleave_joints)
                    continue;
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
        if (config_.parallel_for && velocity_buffer_active_ && island_indices.size() > 1)
            config_.parallel_for(island_indices.size(), solve_one);
        else
            for (std::size_t pos = 0; pos < island_indices.size(); ++pos)
                solve_one(pos);
        std::size_t saved_this_pass = 0;
        if (adaptive_tol) {
            for (std::size_t idx : island_indices)
                saved_this_pass += saved_island_visits_[idx];
            step_statistics_.velocity_constraint_visits_saved += saved_this_pass;
        }
        const std::size_t planned = subset_constraints * std::size_t(iters);
        step_statistics_.contact_visits +=
            planned > saved_this_pass ? planned - saved_this_pass : 0;
        step_statistics_.iteration_count += std::size_t(iters);
        if (use_bias && config_.single_detect && config_.ccd.enabled && config_.contact_hertz <= 0) {
            for (std::size_t idx : island_indices) {
                const auto &island = solver_islands_[idx];
                for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                    const auto ci = order[k];
                    const auto &c = constraints_[ci];
                    if (!c.event_contact ||
                        (c.a->type != BodyType::Static && c.b->type != BodyType::Static))
                        continue;
                    const auto &g = velocity_geometry_[ci];
                    for (int p = 0; p < c.count; ++p) {
                        if (relative_speed(g, p, c.normal) + g.bias[p] >= 0) continue;
                        solve_velocity(ci);
                        break;
                    }
                }
            }
        }
        end_velocity_buffer();
        step_statistics_.velocity_ms += milliseconds(start);
        (void)post_integration;
    }
    void build_velocity_geometry_for(std::size_t index, float dt, float gamma, bool adaptive_subset) {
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
        g.circle_circle = c.circle_circle;
        g.circle_arm_a = c.circle_arm_a;
        g.circle_arm_b = c.circle_arm_b;
        const bool needs_bias = soft_bias_ || config_.lightweight_substeps ||
                                config_.single_detect || adaptive_subset;
        if (c.circle_circle && c.count == 1) {
            const float arm_a = c.circle_arm_a;
            const float arm_b = c.circle_arm_b;
            g.ra[0] = c.normal * arm_a;
            g.rb[0] = -c.normal * arm_b;
            g.bias[0] = 0.0f;
            if (needs_bias) {
                const float separation =
                    (c.b->transform.position + g.rb[0] - c.a->transform.position - g.ra[0]).dot(c.normal);
                if (separation > 0.0f) {
                    g.bias[0] = separation / dt;
                } else if (soft_bias_) {
                    const auto &soft = (ma == 0 || mb == 0) ? static_softness_ : softness_;
                    g.bias[0] = std::max(-config_.max_position_correction / dt,
                                         soft.bias_rate * std::min(0.0f, separation + .001f));
                }
            }
            g.normal_mass[0] = ma + mb + gamma;
            const float tangent_mass = ma + mb + ia * arm_a * arm_a + ib * arm_b * arm_b + gamma;
            g.normal_inv[0] = g.normal_mass[0] > 0 ? 1.0f / g.normal_mass[0] : 0.0f;
            g.tangent_inv[0] = tangent_mass > 0 ? 1.0f / tangent_mass : 0.0f;
            return;
        }
        const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
        const Vec2 center_a = needs_bias ? c.a->center_of_mass(rot_a) : Vec2{};
        const Vec2 center_b = needs_bias ? c.b->center_of_mass(rot_b) : Vec2{};
        for (int k = 0; k < c.count; ++k) {
            const auto point = points_.at(std::size_t(c.point_begin + k));
            g.ra[k] = rotate(point.local_a, rot_a);
            g.rb[k] = rotate(point.local_b, rot_b);
            g.bias[k] = 0;
            if (needs_bias) {
                const float separation = (center_b + g.rb[k] - center_a - g.ra[k]).dot(c.normal);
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
            g.normal_inv[k] = g.normal_mass[k] > 0 ? 1.0f / g.normal_mass[k] : 0.0f;
            g.tangent_inv[k] = tangent_mass > 0 ? 1.0f / tangent_mass : 0.0f;
        }
        if (c.count == 2) {
            float a0 = g.ra[0].cross(c.normal), a1 = g.ra[1].cross(c.normal),
                  b0 = g.rb[0].cross(c.normal), b1 = g.rb[1].cross(c.normal);
            g.k01 = ma + mb + ia * a0 * a1 + ib * b0 * b1;
            g.determinant = g.normal_mass[0] * g.normal_mass[1] - g.k01 * g.k01;
            g.inv_determinant = g.determinant > 1e-8f ? 1.0f / g.determinant : 0.0f;
        }
    }
    void build_velocity_geometry_subset(const std::vector<std::size_t> &island_indices, float dt) {
        const float gamma =
            config_.contact_stiffness > 0 && config_.contact_hertz <= 0 && dt > 0
                ? 1.0f / (dt * dt * config_.contact_stiffness)
                : 0.0f;
        if (active_constraints_.empty()) {
            velocity_geometry_.clear();
            return;
        }
        if (velocity_geometry_.size() < constraints_.size())
            velocity_geometry_.resize(constraints_.size());
        for (std::size_t idx : island_indices) {
            const auto &island = solver_islands_[idx];
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                build_velocity_geometry_for(island_constraints_[k], dt, gamma, config_.adaptive.enabled);
        }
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
        for (auto index : active_constraints_)
            build_velocity_geometry_for(index, dt, gamma, false);
    }
    // A single rigid contact between writable endpoints needs neither the
    // two-point block nor the soft-constraint terms. Keep the order of the
    // normal and friction updates identical to the general buffered solver.
    void solve_dynamic_point(const VelocityGeometry &g) {
        auto &a = solver_bodies_[g.slot_a];
        auto &b = solver_bodies_[g.slot_b];
        auto &p = points_.hot[g.point_begin];
        const Vec2 ra = g.ra[0], rb = g.rb[0];
        auto relative = [&] {
            return (b.velocity + Vec2{-b.angular_velocity * rb.y, b.angular_velocity * rb.x}) -
                   (a.velocity + Vec2{-a.angular_velocity * ra.y, a.angular_velocity * ra.x});
        };
        auto push = [&](Vec2 impulse) {
            a.velocity -= impulse * g.inv_mass_a;
            a.angular_velocity -= ra.cross(impulse) * g.inv_inertia_a;
            b.velocity += impulse * g.inv_mass_b;
            b.angular_velocity += rb.cross(impulse) * g.inv_inertia_b;
        };
        const float old_normal = p.normal_impulse;
        const float delta = (p.target - relative().dot(g.normal) - g.bias[0]) * g.normal_inv[0];
        p.normal_impulse = std::max(0.0f, old_normal + delta);
        // A separating speculative point with no cached impulse cannot exert
        // friction. Never skip unwinding a previous normal or tangent impulse.
        if (p.normal_impulse == 0 && old_normal == 0 && p.tangent_impulse == 0)
            return;
        push(g.normal * (p.normal_impulse - old_normal));
        const float old_tangent = p.tangent_impulse;
        const float limit = g.friction * p.normal_impulse;
        p.tangent_impulse = std::clamp(old_tangent - relative().dot(g.tangent) * g.tangent_inv[0],
                                       -limit, limit);
        push(g.tangent * (p.tangent_impulse - old_tangent));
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
    float relative_speed(const VelocityGeometry &g, int point, Vec2 axis) const {
        return (solver_point_velocity(g, true, g.rb[point]) -
                solver_point_velocity(g, false, g.ra[point])).dot(axis);
    }
    void pack_contacts(PackedContacts &packet, const std::size_t *indices, int uniform_count) {
        packet.second_points = 0;
        packet.scalar = false;
        for (unsigned lane = 0; lane < packet_width; ++lane) {
            const auto &g = velocity_geometry_[indices[lane]];
            const int count = uniform_count ? uniform_count : g.count;
            if (count == 2) packet.second_points |= 1u << lane;
            packet.indices[lane] = indices[lane];
            packet.first[lane] = g.point_begin;
            packet.a.slots[lane] = g.slot_a;
            packet.b.slots[lane] = g.slot_b;
            packet.a.inv_mass[lane] = g.inv_mass_a;
            packet.b.inv_mass[lane] = g.inv_mass_b;
            packet.a.inv_inertia[lane] = g.inv_inertia_a;
            packet.b.inv_inertia[lane] = g.inv_inertia_b;
            packet.normal.set(lane, g.normal);
            packet.tangent.set(lane, g.tangent);
            packet.friction[lane] = g.friction;
            const bool fixed = g.inv_mass_a == 0 || g.inv_mass_b == 0;
            if (lane == 0) packet.fixed = fixed;
            packet.scalar |= !g.movable || (soft_bias_ && fixed != packet.fixed) ||
                             (count == 2 && config_.contact_hertz > 0);
            if (config_.compact_packet_friction)
                packet.friction16[lane] = static_cast<std::uint16_t>(std::bit_cast<std::uint32_t>(g.friction) >> 16);
            for (int k = 0; k < count; ++k) {
                const auto &hot = points_.hot[std::size_t(g.point_begin + k)];
                packet.a.arms[k].set(lane, g.ra[k]);
                packet.b.arms[k].set(lane, g.rb[k]);
                packet.target[k][lane] = count == 2 ? hot.target - g.bias[k] : hot.target;
                packet.tangent_inv[k][lane] = g.tangent_inv[k];
                packet.normal_impulse[k][lane] = hot.normal_impulse;
                packet.tangent_impulse[k][lane] = hot.tangent_impulse;
            }
            packet.block.inv00[lane] = g.normal_inv[0];
            packet.bias[lane] = g.bias[0];
            if (count == 1) {
                if (!uniform_count) {
                    // Neutral row for the unused block lane. Its actual single
                    // point uses the one-point normal kernel.
                    packet.a.arms[1].set(lane, {});
                    packet.b.arms[1].set(lane, {});
                    packet.target[1][lane] = packet.tangent_inv[1][lane] = 0;
                    packet.normal_impulse[1][lane] = packet.tangent_impulse[1][lane] = 0;
                    packet.block.k00[lane] = packet.block.k01[lane] = packet.block.k11[lane] = 0;
                    packet.block.inv_det[lane] = packet.block.inv11[lane] = 0;
                }
            } else {
                packet.block.inv11[lane] = g.normal_inv[1];
                packet.block.k00[lane] = g.normal_mass[0];
                packet.block.k11[lane] = g.normal_mass[1];
                packet.block.k01[lane] = g.k01;
                packet.block.inv_det[lane] = g.inv_determinant;
            }
        }
    }
    void store_packet_lane(const PackedContacts &p, unsigned lane) {
        const int count = (p.second_points & (1u << lane)) ? 2 : 1;
        for (int k = 0; k < count; ++k) {
            auto &hot = points_.hot[p.first[lane] + k];
            hot.normal_impulse = p.normal_impulse[k][lane];
            hot.tangent_impulse = p.tangent_impulse[k][lane];
        }
    }
    void unpack_contacts(const PackedContacts &p) {
        if (!p.scalar)
            for (unsigned lane = 0; lane < packet_width; ++lane) store_packet_lane(p, lane);
    }
    PacketMotion gather_motion(const PacketEndpoint &endpoint) const {
        const auto &v0 = solver_bodies_[endpoint.slots[0]], &v1 = solver_bodies_[endpoint.slots[1]];
        const auto &v2 = solver_bodies_[endpoint.slots[2]], &v3 = solver_bodies_[endpoint.slots[3]];
#if defined(BUTTER_ENABLE_AVX2_PACKETS) && defined(__AVX2__)
        const auto &v4 = solver_bodies_[endpoint.slots[4]], &v5 = solver_bodies_[endpoint.slots[5]];
        const auto &v6 = solver_bodies_[endpoint.slots[6]], &v7 = solver_bodies_[endpoint.slots[7]];
        return {{{v0.velocity.x, v1.velocity.x, v2.velocity.x, v3.velocity.x, v4.velocity.x, v5.velocity.x, v6.velocity.x, v7.velocity.x},
                 {v0.velocity.y, v1.velocity.y, v2.velocity.y, v3.velocity.y, v4.velocity.y, v5.velocity.y, v6.velocity.y, v7.velocity.y}},
                {v0.angular_velocity, v1.angular_velocity, v2.angular_velocity, v3.angular_velocity,
                 v4.angular_velocity, v5.angular_velocity, v6.angular_velocity, v7.angular_velocity}};
#else
        return {{{v0.velocity.x, v1.velocity.x, v2.velocity.x, v3.velocity.x},
                 {v0.velocity.y, v1.velocity.y, v2.velocity.y, v3.velocity.y}},
                {v0.angular_velocity, v1.angular_velocity, v2.angular_velocity, v3.angular_velocity}};
#endif
    }
    void scatter_motion(const PacketEndpoint &endpoint, const PacketMotion &motion, unsigned mask) {
        for (unsigned lane = 0; lane < packet_width; ++lane) {
            if (endpoint.inv_mass[lane] == 0 || !(mask & (1u << lane))) continue;
            auto &body = solver_bodies_[endpoint.slots[lane]];
            body.velocity = motion.linear.get(lane);
            body.angular_velocity = motion.angular[lane];
        }
    }
    static solver_detail::Lanes packet_speed(const PackedContacts &p, const PacketMotion &a,
                                              const PacketMotion &b, int k, const PacketVectors &axis) {
        using namespace solver_detail;
        const auto &ra = p.a.arms[k], &rb = p.b.arms[k];
        const auto vx = sub(sub(b.linear.x, mul(b.angular, rb.y)), sub(a.linear.x, mul(a.angular, ra.y)));
        const auto vy = sub(add(b.linear.y, mul(b.angular, rb.x)), add(a.linear.y, mul(a.angular, ra.x)));
        return add(mul(vx, axis.x), mul(vy, axis.y));
    }
    static void apply_packet_impulse(const PackedContacts &p, PacketMotion &a, PacketMotion &b,
                                     int k, const PacketVectors &axis, const solver_detail::Lanes &delta) {
        using namespace solver_detail;
        const auto ix = mul(axis.x, delta), iy = mul(axis.y, delta);
        a.linear.x = sub(a.linear.x, mul(ix, p.a.inv_mass));
        a.linear.y = sub(a.linear.y, mul(iy, p.a.inv_mass));
        b.linear.x = add(b.linear.x, mul(ix, p.b.inv_mass));
        b.linear.y = add(b.linear.y, mul(iy, p.b.inv_mass));
        const auto &ra = p.a.arms[k], &rb = p.b.arms[k];
        a.angular = sub(a.angular, mul(sub(mul(ra.x, iy), mul(ra.y, ix)), p.a.inv_inertia));
        b.angular = add(b.angular, mul(sub(mul(rb.x, iy), mul(rb.y, ix)), p.b.inv_inertia));
    }
    static void solve_packet_friction(PackedContacts &p, PacketMotion &a, PacketMotion &b,
                                      int k, unsigned mask, const solver_detail::Lanes &friction) {
        using namespace solver_detail;
        auto &old = p.tangent_impulse[k];
        const auto speed = packet_speed(p, a, b, k, p.tangent);
        const auto impulse = friction_packet(old, speed, p.tangent_inv[k], mul(friction, p.normal_impulse[k]));
        const auto next = select_lanes(mask, impulse, old);
        apply_packet_impulse(p, a, b, k, p.tangent, sub(next, old));
        old = next;
    }
    void solve_packet(PackedContacts &p, int count, bool compact) {
        using namespace solver_detail;
        if (p.scalar) {
            for (auto ci : p.indices) solve_velocity(ci);
            return;
        }
        auto a = gather_motion(p.a), b = gather_motion(p.b);
        const auto speed = packet_speed(p, a, b, 0, p.normal);
        auto &old = p.normal_impulse[0];
        unsigned mask = packet_mask;
        if (count == 1) {
            const auto &soft = p.fixed ? static_softness_ : softness_;
            const auto next = normal_packet(old, p.target[0], speed, p.bias, p.block.inv00,
                                            soft.mass_scale, soft.impulse_scale);
            apply_packet_impulse(p, a, b, 0, p.normal, sub(next, old));
            old = next;
        } else {
            auto &old1 = p.normal_impulse[1];
            const auto rhs0 = sub(p.target[0], speed);
            const auto rhs1 = sub(p.target[1], packet_speed(p, a, b, 1, p.normal));
            auto result = two_point_normal_packet(p.block, old, old1, rhs0, rhs1);
            mask = result.solved;
            if (count == 0) {
                const auto singles = normal_packet(old, p.target[0], speed, p.bias, p.block.inv00, 1, 0);
                result.first = select_lanes(p.second_points, result.first, singles);
                mask |= packet_mask ^ p.second_points;
            }
            const auto next = select_lanes(mask, result.first, old);
            const auto next1 = select_lanes(mask & p.second_points, result.second, old1);
            apply_packet_impulse(p, a, b, 0, p.normal, sub(next, old));
            apply_packet_impulse(p, a, b, 1, p.normal, sub(next1, old1));
            old = next;
            old1 = next1;
        }
        auto friction = p.friction;
        if (compact)
            for (unsigned lane = 0; lane < packet_width; ++lane)
                friction[lane] = std::bit_cast<float>(std::uint32_t(p.friction16[lane]) << 16);
        solve_packet_friction(p, a, b, 0, mask, friction);
        if (count != 1) solve_packet_friction(p, a, b, 1, mask & p.second_points, friction);
        scatter_motion(p.a, a, mask);
        scatter_motion(p.b, b, mask);
        // Failed lanes still own their pre-sweep impulses. Hand just those
        // lanes to the point solver, then take its updated impulses back.
        if (mask != packet_mask) {
            for (unsigned lane = 0; lane < packet_width; ++lane) {
                if (mask & (1u << lane)) continue;
                store_packet_lane(p, lane);
                solve_velocity(p.indices[lane]);
                for (int k = 0; k < 2; ++k) {
                    const auto &hot = points_.hot[p.first[lane] + k];
                    p.normal_impulse[k][lane] = hot.normal_impulse;
                    p.tangent_impulse[k][lane] = hot.tangent_impulse;
                }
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
            if (!obstacle_near(sweep, ignore_obstacle)) {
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
                    const auto initial = ccd_detail::separation_query<false>(*a.shape, projection.at(0), *b.shape, bt);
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
    static constexpr float position_slop = 0.001f;
    struct PositionBody {
        Vec2 center{};
        float angle{};
        Rot rotation{};
        float ma{}, ia{};
        Vec2 support_normal{};
        bool corrected{};
        const Body *ignore{};
        void correct(Vec2 delta, float turn, const Body *obstacle) {
            center += delta;
            const float next_angle = angle + turn;
            if (next_angle != angle) {
                angle = next_angle;
                rotation = Rot(angle);
            }
            if (!corrected) ignore = obstacle;
            else if (ignore != obstacle) ignore = nullptr;
            corrected = true;
        }
    };
    float buffered_relaxation_{};
    std::vector<PositionBody> position_bodies_;
    std::vector<ContactDiagnostic> position_trace_;
    std::vector<std::uint32_t> position_slots_;
    std::vector<unsigned char> position_active_;

    void prepare_position_bodies(const SolverIsland &island) {
        position_trace_.clear();
        position_slots_.reserve(bodies_.size());
        position_bodies_.resize(bodies_.size());
        position_active_.resize(bodies_.size());
        for (auto k = island.constraint_begin; k < island.constraint_end; ++k) {
            const auto &c = constraints_[island_constraints_[k]];
            for (const Body *b : {c.a, c.b}) {
                if (position_active_[b->slot]) continue;
                position_active_[b->slot] = 1;
                position_slots_.push_back(b->slot);
                const Rot rot = contact_rotation(*b);
                position_bodies_[b->slot] = {b->center_of_mass(rot), b->transform.angle, rot,
                                             inv_mass(*b), inv_inertia(*b)};
            }
            if (config_.single_detect && config_.ccd.enabled && c.count == 2 &&
                std::max(c.manifold.points[0].separation, c.manifold.points[1].separation) <= position_slop) {
                if (c.a->type == BodyType::Static) position_bodies_[c.b->slot].support_normal = c.normal;
                else if (c.b->type == BodyType::Static) position_bodies_[c.a->slot].support_normal = -c.normal;
            }
        }
    }
    void finish_position_bodies() {
        for (auto slot : position_slots_) {
            position_active_[slot] = 0;
            const auto &pose = position_bodies_[slot];
            if (!pose.corrected) continue;
            auto &body = *bodies_[slot];
            const Transform before = body.transform;
            body.transform = {pose.center - rotate(body.local_center, pose.rotation), pose.angle};
            guard_projection(body, before, body_projection_radius(slot), pose.ignore);
            if (!config_.track_direct_field_writes) engine_mutations_.mark(slot);
        }
        position_slots_.clear();
        // Buffered corrections publish at the end of the pass. Observers see
        // the committed, guarded endpoints for each contributing correction.
        for (auto &trace : position_trace_) {
            trace.after_a = trace.a->transform;
            trace.after_b = trace.b->transform;
            if (on_contact_diagnostic) on_contact_diagnostic(trace);
        }
        position_trace_.clear();
    }
    template<bool Buffered = false>
    void solve_position(Constraint &c, bool enforce_support = false) {
        const Body *ignore_a = c.b->type != BodyType::Dynamic ? c.b : nullptr;
        const Body *ignore_b = c.a->type != BodyType::Dynamic ? c.a : nullptr;
        PositionBody *a = nullptr, *b = nullptr;
        float ma, mb, ia, ib;
        Rot rot_a, rot_b;
        Vec2 center_a, center_b;
        if constexpr (Buffered) {
            a = &position_bodies_[c.a->slot];
            b = &position_bodies_[c.b->slot];
            ma = a->ma; mb = b->ma; ia = a->ia; ib = b->ia;
            // A flat two-point support already constrains normal translation
            // and tilt. Assign a parallel compressive correction to the free
            // endpoint instead of pushing the supported face through its floor.
            if (enforce_support && ma > 0 && mb > 0 && c.count == 2) {
                constexpr float parallel_faces = .9999f;
                if (a->support_normal.dot(c.normal) > parallel_faces) {
                    ma = ia = 0;
                } else if (b->support_normal.dot(c.normal) < -parallel_faces) {
                    mb = ib = 0;
                }
            }
            rot_a = a->rotation; rot_b = b->rotation;
            center_a = a->center; center_b = b->center;
        } else {
            ma = inv_mass(*c.a); mb = inv_mass(*c.b);
            ia = inv_inertia(*c.a); ib = inv_inertia(*c.b);
            rot_a = contact_rotation(*c.a); rot_b = contact_rotation(*c.b);
            center_a = c.a->center_of_mass(rot_a); center_b = c.b->center_of_mass(rot_b);
        }
        if (ma + mb <= 0) return;
        // Standard substeps reclip after each integration window; use the face
        // from that detection for its short projection pass. Single-window and
        // lightweight solves carry the face with the rotating reference body.
        const auto reference = (Buffered || config_.substeps <= 1 || config_.lightweight_substeps || config_.single_detect)
                                   ? c.manifold.reference : ReferenceFace::None;
        for (int k = 0; k < c.count; ++k) {
            const auto point_index = std::size_t(c.point_begin + k);
            Vec2 normal = c.normal;
            if (reference == ReferenceFace::A &&
                (Buffered ? a->angle : c.a->transform.angle) != c.detected_a.angle)
                normal = rotate(c.local_normal, rot_a);
            else if (reference == ReferenceFace::B &&
                     (Buffered ? b->angle : c.b->transform.angle) != c.detected_b.angle)
                normal = rotate(c.local_normal, rot_b);
            // Lever arms are measured from the centroids, so the world contact
            // points have to be reconstructed from them.
            Vec2 ra = rotate(points_.local_a[point_index], rot_a), rb = rotate(points_.local_b[point_index], rot_b);
            float separation = (center_b + rb - center_a - ra).dot(normal);
            float correction =
                std::clamp(-separation - position_slop, 0.0f, config_.max_position_correction);
            step_statistics_.max_penetration =
                std::max(step_statistics_.max_penetration, -separation);
            step_statistics_.max_correction = std::max(step_statistics_.max_correction, correction);
            if (correction == 0)
                continue;
            ++step_statistics_.position_corrections;
            float na = ra.cross(normal), nb = rb.cross(normal);
            const float relaxation = config_.solver_mode == SolverMode::PBD
                                         ? 1.0f
                                         : std::clamp(Buffered ? buffered_relaxation_ : config_.position_relaxation, 0.0f, 1.0f);
            const float k00 = ma + mb + ia * na * na + ib * nb * nb;
            float impulse = correction * relaxation / k00;
            float torque_a = na * impulse, torque_b = nb * impulse;
            // Project a supporting face as a block. Sequential corner
            // corrections impart a spurious tilt to a level, loaded face.
            // A singular block or a corner that would have to pull retains
            // the unilateral point solve and refreshes the second lever arm.
            if (k == 0 && c.count == 2) {
                const Vec2 ra1 = rotate(points_.local_a[point_index + 1], rot_a);
                const Vec2 rb1 = rotate(points_.local_b[point_index + 1], rot_b);
                const float separation1 = (center_b + rb1 - center_a - ra1).dot(normal);
                const float correction1 =
                    std::clamp(-separation1 - position_slop, 0.0f, config_.max_position_correction);
                const float na1 = ra1.cross(normal), nb1 = rb1.cross(normal);
                const float k11 = ma + mb + ia * na1 * na1 + ib * nb1 * nb1;
                const float k01 = ma + mb + ia * na * na1 + ib * nb * nb1;
                const float det = k00 * k11 - k01 * k01;
                if (correction1 > 0 && det > 1e-5f * k00 * k11) {
                    const float x0 = (k11 * correction - k01 * correction1) / det;
                    const float x1 = (k00 * correction1 - k01 * correction) / det;
                    if (x0 >= 0 && x1 >= 0) {
                        impulse = relaxation * (x0 + x1);
                        torque_a = relaxation * (na * x0 + na1 * x1);
                        torque_b = relaxation * (nb * x0 + nb1 * x1);
                        separation = std::min(separation, separation1);
                        step_statistics_.max_penetration =
                            std::max(step_statistics_.max_penetration, -separation);
                        step_statistics_.max_correction =
                            std::max(step_statistics_.max_correction, correction1);
                        ++step_statistics_.position_corrections;
                        ++k;
                    }
                }
            }
            constexpr float kMaxAngularStep = 0.13962634f; // 8 degrees, matching Box2D.
            const float da = std::clamp(-torque_a * ia, -kMaxAngularStep, kMaxAngularStep);
            const float db = std::clamp(torque_b * ib, -kMaxAngularStep, kMaxAngularStep);
            if constexpr (Buffered) {
                if (on_contact_diagnostic)
                    position_trace_.push_back({c.a, c.b, c.a->velocity, c.b->velocity, normal,
                                               -separation, c.a->transform, c.b->transform});
                if (ma > 0) a->correct(-normal * (impulse * ma), da, ignore_a);
                if (mb > 0) b->correct(normal * (impulse * mb), db, ignore_b);
                rot_a = a->rotation; rot_b = b->rotation;
                center_a = a->center; center_b = b->center;
            } else {
                const auto before_a = c.a->transform, before_b = c.b->transform;
                c.a->transform.position -= normal * (impulse * ma);
                c.b->transform.position += normal * (impulse * mb);
                if (da != 0.0f)
                    c.a->rotate_by(da);
                if (db != 0.0f)
                    c.b->rotate_by(db);
                if (ma > 0)
                    guard_projection(*c.a, before_a, c.projection_radius_a, ignore_a);
                if (mb > 0)
                    guard_projection(*c.b, before_b, c.projection_radius_b, ignore_b);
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
                    rot_a = contact_rotation(*c.a);
                    rot_b = contact_rotation(*c.b);
                    center_a = c.a->center_of_mass(rot_a);
                    center_b = c.b->center_of_mass(rot_b);
                }
            }
        }
    }
    // Static floors do not merge unrelated islands. Contacts and joints connect
    // dynamic bodies; an island sleeps only when every member is quiet.
    // Uses direct `body.slot` indexing (O(V + E), no pointer sorting or binary search).
    std::vector<Body *> island_bodies_, previous_island_bodies_;
    std::vector<std::pair<Body *, Body *>> island_edges_, previous_island_edges_;
    std::vector<Body *> sleep_members_;
    std::vector<std::size_t> sleep_cursor_;
    std::vector<std::span<Body *>> island_groups_;
    const std::vector<std::span<Body *>> &islands() {
        island_edges_.clear();
        const std::size_t slots = bodies_.size();
        if (dynamic_bodies_dirty_) {
            cached_dynamic_bodies_.clear();
            for (auto &b : bodies_)
                if (b->type == BodyType::Dynamic)
                    cached_dynamic_bodies_.push_back(b.get());
            dynamic_bodies_dirty_ = false;
        }
        island_bodies_ = cached_dynamic_bodies_;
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
        previous_island_edges_.reserve(island_edges_.capacity());
        previous_island_edges_ = island_edges_;
        island_parents_.resize(slots);
        for (const auto *body : island_bodies_) island_parents_[body->slot] = -1;
        for (auto [a, b] : island_edges_)
            join_islands(a->slot, b->slot);
        // Union roots store the negative component size. Lay every group's
        // members into a single reusable buffer, in stable body-slot order.
        sleep_members_.resize(island_bodies_.size());
        sleep_cursor_.resize(slots);
        island_groups_.clear();
        std::size_t offset = 0;
        for (auto *b : island_bodies_) {
            const auto parent = island_parents_[b->slot];
            if (parent >= 0) continue;
            const auto count = std::size_t(-parent);
            sleep_cursor_[b->slot] = offset;
            island_groups_.emplace_back(sleep_members_.data() + offset, count);
            offset += count;
        }
        for (auto *b : island_bodies_)
            sleep_members_[sleep_cursor_[island_root(b->slot)]++] = b;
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
