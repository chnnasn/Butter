#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    // An ordered open hinge chain has a block tridiagonal effective mass
    // matrix: only adjacent rows share a body. Eliminate 2x2 blocks in double
    // precision so long chains do not lose the small last pivot.
    struct ChainMatrix {
        double xx{}, xy{}, yx{}, yy{};
        ChainMatrix operator*(const ChainMatrix &b) const {
            return {xx * b.xx + xy * b.yx, xx * b.xy + xy * b.yy,
                    yx * b.xx + yy * b.yx, yx * b.xy + yy * b.yy};
        }
    };
    struct ChainRow {
        ChainMatrix upper;
        double x{}, y{};
    };
    std::vector<ChainRow> chain_rows_;
    std::vector<unsigned char> chain_seen_;
    bool solve_hinge_chain(const SolverIsland &island) {
        const auto count = island.joint_end - island.joint_begin;
        if (count < 2 || island.constraint_begin != island.constraint_end)
            return false;
        auto hinge = [&](std::size_t i) -> const PreparedHinge & {
            return prepared_hinges_[island_joints_[island.joint_begin + i]];
        };
        for (std::size_t i = 0; i < count; ++i) {
            if (joints_[island_joints_[island.joint_begin + i]]->kind != JointKind::Hinge)
                return false;
            const auto &h = hinge(i);
            if (!h.active || !h.has_block || h.has_motor || h.has_limit || h.mb <= 0 ||
                (i && hinge(i - 1).slot_b != h.slot_a))
                return false;
        }
        // Reject loops and repeated nodes, which add off-band couplings.
        chain_seen_.resize(bodies_.size());
        for (std::size_t i = 0; i < count; ++i)
            chain_seen_[hinge(i).slot_b] = 0;
        chain_seen_[hinge(0).slot_a] = 1;
        for (std::size_t i = 0; i < count; ++i) {
            auto &seen = chain_seen_[hinge(i).slot_b];
            if (seen) return false;
            seen = 1;
        }

        chain_rows_.resize(count);
        ChainMatrix lower{};
        for (std::size_t i = 0; i < count; ++i) {
            const auto &h = hinge(i);
            const double m = double(h.ma) + h.mb, ia = h.ia, ib = h.ib;
            double xx = m + ia * h.ra.y * h.ra.y + ib * h.rb.y * h.rb.y;
            double xy = -ia * h.ra.x * h.ra.y - ib * h.rb.x * h.rb.y;
            double yy = m + ia * h.ra.x * h.ra.x + ib * h.rb.x * h.rb.x;
            const auto a = point_velocity(*h.joint->a, h.ra);
            const auto b = point_velocity(*h.joint->b, h.rb);
            double x = double(a.x) - b.x, y = double(a.y) - b.y;
            if (i) {
                const auto &prev = chain_rows_[i - 1];
                const auto correction = lower * prev.upper;
                xx -= correction.xx;
                xy -= correction.xy;
                yy -= correction.yy;
                x -= lower.xx * prev.x + lower.xy * prev.y;
                y -= lower.yx * prev.x + lower.yy * prev.y;
            }
            const double det = xx * yy - xy * xy;
            if (!(xx > 0 && yy > 0 && det > 1e-12 * xx * yy))
                return false;
            const ChainMatrix inverse{yy / det, -xy / det, -xy / det, xx / det};
            auto &row = chain_rows_[i];
            row.x = inverse.xx * x + inverse.xy * y;
            row.y = inverse.yx * x + inverse.yy * y;
            if (i + 1 < count) {
                // Coupling on the shared body is -M^-1 - I^-1 perp(rb) perp(ra)^T.
                const Vec2 r = hinge(i + 1).ra;
                const ChainMatrix upper{-h.mb - ib * h.rb.y * r.y, ib * h.rb.y * r.x,
                                        ib * h.rb.x * r.y, -h.mb - ib * h.rb.x * r.x};
                row.upper = inverse * upper;
                lower = {upper.xx, upper.yx, upper.xy, upper.yy};
            }
        }
        for (auto i = count; i-- > 0;) {
            auto &row = chain_rows_[i];
            if (i + 1 < count) {
                const auto &next = chain_rows_[i + 1];
                row.x -= row.upper.xx * next.x + row.upper.xy * next.y;
                row.y -= row.upper.yx * next.x + row.upper.yy * next.y;
            }
            constexpr double limit = std::numeric_limits<float>::max();
            if (!(std::abs(row.x) <= limit && std::abs(row.y) <= limit))
                return false;
        }
        // These are corrections to the warm start, not total joint impulses.
        for (std::size_t i = 0; i < count; ++i) {
            const auto &h = hinge(i);
            const Vec2 delta{float(chain_rows_[i].x), float(chain_rows_[i].y)};
            h.joint->impulse += delta;
            if (h.ma > 0) {
                h.joint->a->velocity -= delta * h.ma;
                h.joint->a->angular_velocity -= h.ra.cross(delta) * h.ia;
            }
            h.joint->b->velocity += delta * h.mb;
            h.joint->b->angular_velocity += h.rb.cross(delta) * h.ib;
        }
        ++step_statistics_.direct_chain_solves;
        return true;
    }

    // An unbranched stack with parallel faces and no transverse motion has
    // a one-dimensional normal problem. Work in the support direction. First
    // propagate lower velocity bounds up the stack, then transmit loads back
    // down. Commit only if the candidate satisfies complementarity and both
    // ends of every face can carry their share without pulling.
    struct StackLink {
        const VelocityGeometry *support{};
        Body *above{};
        float speed{}, impulse[2]{};
        bool separating{};
    };
    std::vector<StackLink> stack_links_;
    bool solve_rigid_stack(const SolverIsland &island, Vec2 up) {
        const auto count = island.constraint_end - island.constraint_begin;
        if (count < 2 || island.joint_begin != island.joint_end)
            return false;
        for (auto k = island.constraint_begin; k < island.constraint_end; ++k) {
            const auto &g = velocity_geometry_[island_constraints_[k]];
            if (g.count != 2 || g.bias[0] != g.bias[1] || g.normal.cross(up) != 0 ||
                std::abs(g.normal.dot(up)) != 1 || g.a->angular_velocity != 0 ||
                g.b->angular_velocity != 0 || g.a->velocity.cross(up) != 0 ||
                g.b->velocity.cross(up) != 0)
                return false;
            const auto *hot = points_.hot.data() + g.point_begin;
            if (hot[0].target != 0 || hot[1].target != 0)
                return false;
        }

        stack_links_.resize(bodies_.size());
        for (auto k = island.constraint_begin; k < island.constraint_end; ++k) {
            const auto &g = velocity_geometry_[island_constraints_[k]];
            stack_links_[g.slot_a] = {};
            stack_links_[g.slot_b] = {};
        }
        Body *base = nullptr;
        for (auto k = island.constraint_begin; k < island.constraint_end; ++k) {
            const auto &g = velocity_geometry_[island_constraints_[k]];
            const bool forward = g.normal.dot(up) > 0;
            Body *lower = forward ? g.a : g.b, *upper = forward ? g.b : g.a;
            auto &bottom = stack_links_[lower->slot];
            auto &top = stack_links_[upper->slot];
            if (!upper->is_dynamic() || top.support || bottom.above)
                return false;
            if (!lower->is_dynamic()) {
                if (base || lower->type != BodyType::Static)
                    return false;
                base = lower;
            }
            bottom.above = upper;
            top.support = &g;
        }
        if (!base) return false;

        Body *body = base;
        float speed = 0;
        for (std::size_t i = 0; i < count; ++i) {
            body = stack_links_[body->slot].above;
            if (!body) return false;
            auto &link = stack_links_[body->slot];
            const float limit = speed - link.support->bias[0];
            const float free_speed = body->velocity.dot(up);
            link.separating = free_speed > limit;
            link.speed = speed = std::max(limit, free_speed);
        }

        double load = 0, moment = 0;
        while (body != base) {
            auto &link = stack_links_[body->slot];
            const auto &g = *link.support;
            const bool forward = body == g.b;
            const auto *upper = forward ? g.rb : g.ra;
            const auto *lower = forward ? g.ra : g.rb;
            load += (double(link.speed) - body->velocity.dot(up)) / body->inverse_mass;
            if (link.separating && load != 0) return false;
            // Resolve the resultant impulse and moment about this body's COM.
            const double x0 = upper[0].cross(up), x1 = upper[1].cross(up);
            if (x0 == x1) return false;
            const double p0 = (moment - x1 * load) / (x0 - x1);
            const double p1 = load - p0;
            if (!(p0 >= 0 && p1 >= 0 && load <= std::numeric_limits<float>::max()))
                return false;
            link.impulse[0] = float(p0);
            link.impulse[1] = float(p1);
            moment = lower[0].cross(up) * p0 + lower[1].cross(up) * p1;
            body = forward ? g.a : g.b;
        }
        for (body = stack_links_[base->slot].above; body; body = stack_links_[body->slot].above) {
            const auto &link = stack_links_[body->slot];
            body->velocity = up * link.speed;
            auto *hot = points_.hot.data() + link.support->point_begin;
            for (int p = 0; p < 2; ++p) {
                hot[p].normal_impulse = link.impulse[p];
                hot[p].tangent_impulse = 0;
            }
        }
        return true;
    }

    // Initial passes have already transformed both anchors for the solver.
    // Substeps that warm before geometry is built still use warm_start_contact.
    void warm_start_prepared(std::size_t ci) {
        const auto &g = velocity_geometry_[ci];
        for (int k = 0; k < g.count; ++k) {
            const auto &p = points_.hot[g.point_begin + k];
            if (p.normal_impulse == 0 && p.tangent_impulse == 0) continue;
            if (p.normal_impulse > 0) ++step_statistics_.warm_started_points;
            apply_geometry(g, g.ra[k], g.rb[k],
                           g.normal * p.normal_impulse + g.tangent * p.tangent_impulse);
        }
    }

    // Solve eligible islands before any cached impulse changes free velocities.
    // Other islands retain their usual warm start and iterative solve.
    std::size_t prepare_rigid_stacks(int iters) {
        const auto gravity = config_.gravity;
        if (!config_.direct_stack_solver || !config_.single_detect || config_.substeps != 1 ||
            config_.contact_hertz > 0 || config_.contact_stiffness > 0 || config_.graph_colored_simd ||
            (gravity.x == 0) == (gravity.y == 0) || active_constraints_.size() < 2 || iters < 1) {
            for (auto ci : active_constraints_) warm_start_prepared(ci);
            return 0;
        }
        const Vec2 up = gravity.x == 0 ? Vec2{0, gravity.y < 0 ? 1.f : -1.f}
                                       : Vec2{gravity.x < 0 ? 1.f : -1.f, 0};
        std::size_t solved = 0;
        for (auto &island : solver_islands_) {
            island.direct_stack = solve_rigid_stack(island, up);
            if (island.direct_stack) {
                solved += island.constraint_end - island.constraint_begin;
                ++step_statistics_.direct_stack_solves;
            } else {
                for (auto k = island.constraint_begin; k < island.constraint_end; ++k)
                    warm_start_prepared(island_constraints_[k]);
            }
        }
        step_statistics_.velocity_constraint_visits_saved += solved * std::size_t(iters - 1);
        return solved;
    }
