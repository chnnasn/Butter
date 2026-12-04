#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

// P2: Support-graph analytic load warm-start seed.
//
// Strictly provides an initial normal-impulse seed for cold-started or
// under-loaded contacts in acyclic vertical/gravity-supported islands (e.g.,
// tall stacks or high mass-ratio stacks). Never modifies contact softness or
// bias, never overwrites already-converged persistent warm-start impulses, and
// never zeroes existing tangential friction impulses.

    struct SupportEdge {
        std::size_t constraint_index{};
        int lower_local{-1}; // -1 means static support
        int upper_local{-1};
    };

    std::vector<int> support_slot_to_local_;
    std::vector<SupportEdge> support_edges_;
    std::vector<int> support_indegree_;
    std::vector<int> support_down_count_;
    std::vector<int> support_queue_;
    std::vector<int> support_topo_;
    std::vector<float> support_load_mass_;
    std::vector<std::vector<int>> support_adj_up_;
    std::vector<std::vector<int>> support_adj_down_edges_;
    std::vector<float> support_seed_impulses_;

    // Returns true if the island received analytic load seeding.
    bool apply_analytic_load_warmstart(std::size_t island_index, float window) {
        const auto &cfg = config_.adaptive;
        if (!cfg.analytic_load_warmstart || window <= 0.0f)
            return false;
        const auto &island = solver_islands_[island_index];
        // Reject islands with joints (articulated chains/loops).
        if (island.joint_begin != island.joint_end)
            return false;
        const std::size_t body_count = island.body_end - island.body_begin;
        if (int(body_count) < cfg.analytic_min_island_size ||
            int(body_count) > cfg.analytic_max_island_size)
            return false;
        const float g_sq = config_.gravity.length_squared();
        if (g_sq <= 1e-8f)
            return false;

        // Check cooldown across bodies in this island.
        for (std::size_t bi = island.body_begin; bi < island.body_end; ++bi) {
            const std::size_t slot = adaptive_island_bodies_[bi];
            if (slot < slot_analytic_cooldown_.size() && slot_analytic_cooldown_[slot] > 0)
                return false;
        }

        // Only trigger when at least one contact is cold-started (zero impulse)
        // or the island had high residual on the previous frame. Steady-state
        // converged contacts already have exact persistent warm-start (including
        // torque-balanced load split and tangential friction).
        bool needs_seed = (island_index < island_states_.size() &&
                           island_states_[island_index].prev_residual >
                               cfg.impulse_residual_tolerance * 2.0f);
        if (!needs_seed) {
            for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
                const auto &c = constraints_[island_constraints_[k]];
                for (int p = 0; p < c.count; ++p) {
                    if (points_.hot[std::size_t(c.point_begin + p)].normal_impulse <= 1e-6f) {
                        needs_seed = true;
                        break;
                    }
                }
                if (needs_seed) break;
            }
        }
        if (!needs_seed)
            return false;

        const float g_mag = std::sqrt(g_sq);
        const Vec2 up = config_.gravity * (-1.0f / g_mag);
        constexpr float kCos30Deg = 0.8660254f;

        // Map body slots in this island to dense local indices [0, body_count).
        if (support_slot_to_local_.size() < bodies_.size())
            support_slot_to_local_.assign(bodies_.size(), -1);
        for (std::size_t i = 0; i < body_count; ++i)
            support_slot_to_local_[adaptive_island_bodies_[island.body_begin + i]] = int(i);

        auto clear_local_map = [&]() {
            for (std::size_t i = 0; i < body_count; ++i)
                support_slot_to_local_[adaptive_island_bodies_[island.body_begin + i]] = -1;
        };

        support_edges_.clear();
        support_indegree_.assign(body_count, 0);
        support_down_count_.assign(body_count, 0);
        support_adj_up_.resize(body_count);
        support_adj_down_edges_.resize(body_count);
        for (std::size_t i = 0; i < body_count; ++i) {
            support_adj_up_[i].clear();
            support_adj_down_edges_[i].clear();
        }

        // Build directed support graph: lower -> upper.
        for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k) {
            const std::size_t ci = island_constraints_[k];
            const auto &c = constraints_[ci];
            if (c.count <= 0) continue;
            if (c.a->type == BodyType::Kinematic || c.b->type == BodyType::Kinematic) {
                clear_local_map();
                return false; // Kinematic support rejected per spec.
            }
            // c.normal points from A to B.
            const float dot_up = c.normal.dot(up);
            if (std::abs(dot_up) < kCos30Deg)
                continue; // Side/wall contact, not a vertical support edge.

            const Body *lower = dot_up > 0.0f ? c.a : c.b;
            const Body *upper = dot_up > 0.0f ? c.b : c.a;
            if (!upper->is_dynamic())
                continue;

            // Verify contact centroid is above lower body's COM when lower is dynamic.
            if (lower->is_dynamic()) {
                Vec2 centroid{};
                const Rot rot_l = contact_rotation(*lower);
                const Vec2 com_l = lower->center_of_mass(rot_l);
                for (int p = 0; p < c.count; ++p) {
                    const std::size_t pi = std::size_t(c.point_begin + p);
                    const Vec2 &local_pt = (lower == c.a) ? points_.local_a[pi] : points_.local_b[pi];
                    centroid += com_l + rotate(local_pt, rot_l);
                }
                centroid = centroid * (1.0f / float(c.count));
                if ((centroid - com_l).dot(up) <= 0.0f)
                    continue;
            }

            const int u_idx = support_slot_to_local_[upper->slot];
            if (u_idx < 0) continue;
            const int l_idx = lower->is_dynamic() ? support_slot_to_local_[lower->slot] : -1;
            const int edge_id = int(support_edges_.size());
            support_edges_.push_back(SupportEdge{ci, l_idx, u_idx});
            support_adj_down_edges_[std::size_t(u_idx)].push_back(edge_id);
            ++support_down_count_[std::size_t(u_idx)];
            if (l_idx >= 0) {
                support_adj_up_[std::size_t(l_idx)].push_back(u_idx);
                ++support_indegree_[std::size_t(u_idx)];
            }
        }

        clear_local_map();

        if (support_edges_.empty())
            return false;

        // Kahn topological sort to verify acyclicity (lower -> upper).
        support_queue_.clear();
        support_topo_.clear();
        for (std::size_t i = 0; i < body_count; ++i) {
            if (support_indegree_[i] == 0)
                support_queue_.push_back(int(i));
        }
        for (std::size_t head = 0; head < support_queue_.size(); ++head) {
            const int u = support_queue_[head];
            support_topo_.push_back(u);
            for (int v : support_adj_up_[std::size_t(u)]) {
                if (--support_indegree_[std::size_t(v)] == 0)
                    support_queue_.push_back(v);
            }
        }
        if (support_topo_.size() != body_count)
            return false; // Cycle detected -> standard warm-start.

        // Reverse topological order (top-down): accumulate prefix mass and
        // distribute load across supporting contacts.
        support_load_mass_.resize(body_count);
        for (std::size_t i = 0; i < body_count; ++i)
            support_load_mass_[i] = bodies_[adaptive_island_bodies_[island.body_begin + i]]->mass;

        bool seeded_any = false;
        for (std::size_t idx = support_topo_.size(); idx-- > 0;) {
            const std::size_t u = std::size_t(support_topo_[idx]);
            const int down_k = support_down_count_[u];
            if (down_k <= 0) continue;
            const float share_mass = support_load_mass_[u] / float(down_k);
            for (int edge_id : support_adj_down_edges_[u]) {
                const auto &e = support_edges_[std::size_t(edge_id)];
                if (e.lower_local >= 0)
                    support_load_mass_[std::size_t(e.lower_local)] += share_mass;
                const auto &c = constraints_[e.constraint_index];
                if (c.count <= 0) continue;
                const float target_point_impulse =
                    (share_mass * g_mag * window) / float(c.count);
                for (int p = 0; p < c.count; ++p) {
                    auto &hot = points_.hot[std::size_t(c.point_begin + p)];
                    // Only seed cold-started or severely under-loaded contacts;
                    // preserve converged impulses and never zero tangent_impulse.
                    if (hot.normal_impulse < 0.5f * target_point_impulse) {
                        hot.normal_impulse = target_point_impulse;
                        seeded_any = true;
                    }
                }
            }
        }

        if (seeded_any) {
            ++step_statistics_.analytic_islands;
            if (island_index < island_states_.size())
                island_states_[island_index].path = AdaptiveSolvePath::AnalyticLoad;
        }
        return seeded_any;
    }
