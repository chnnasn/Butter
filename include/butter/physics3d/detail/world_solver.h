#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

void pack_solver_body(std::size_t i) {
    const Body &b = *bodies_[i];
    SolverBody &sb = solver_bodies_[i];
    sb.vx = b.velocity.x; sb.vy = b.velocity.y; sb.vz = b.velocity.z;
    sb.wx = b.angular_velocity.x; sb.wy = b.angular_velocity.y; sb.wz = b.angular_velocity.z;
    if (b.type == BodyType::Dynamic && !b.sleeping && b.inverse_mass > 0.0f) {
        sb.inv_mass = b.inverse_mass;
        sb.linear_inv_mass = b.project_linear({sb.inv_mass, sb.inv_mass, sb.inv_mass});
        const Mat3 iw = cached_inverse_inertia(b);
        sb.i00 = iw.m[0][0]; sb.i01 = iw.m[0][1]; sb.i02 = iw.m[0][2];
        sb.i11 = iw.m[1][1]; sb.i12 = iw.m[1][2]; sb.i22 = iw.m[2][2];
    } else {
        sb.inv_mass = 0.0f;
        sb.i00 = sb.i01 = sb.i02 = sb.i11 = sb.i12 = sb.i22 = 0.0f;
    }
}

// Only contact islands use the packed velocities. Prepare shared static
// and kinematic endpoints before dispatching any workers.
void pack_contact_island(const SolverIsland &isl) {
    if (isl.constraints.empty()) return;
    for (const auto slot : isl.bodies) pack_solver_body(slot);
    for (const auto ci : isl.constraints) {
        const auto &c = constraints_[ci];
        if (!c.a->is_dynamic()) pack_solver_body(c.body_a);
        if (!c.b->is_dynamic()) pack_solver_body(c.body_b);
    }
}

void unpack_solver_bodies(std::span<const std::uint32_t> indices) {
    for (std::uint32_t i : indices) {
        Body &b = *bodies_[i];
        if (b.type != BodyType::Dynamic || b.sleeping || b.inverse_mass <= 0.0f)
            continue;
        const SolverBody &sb = solver_bodies_[i];
        b.velocity = {sb.vx, sb.vy, sb.vz};
        b.angular_velocity = {sb.wx, sb.wy, sb.wz};
    }
}

std::vector<std::uint32_t> union_parents_;
std::vector<int> root_islands_;
struct IslandCounts { std::size_t bodies{}, constraints{}, joints{}; };
std::vector<IslandCounts> island_counts_;
std::vector<std::uint32_t> island_body_slots_;
std::vector<std::size_t> island_constraint_slots_, island_joint_slots_;
std::vector<std::size_t> position_joints_;

void build_solver_islands() {
    if (config_.cache_solver_islands && solver_islands_valid_) {
        ++step_statistics_.solver_island_reuses;
        step_statistics_.solver_islands = solver_islands_.size();
        return;
    }
    ++step_statistics_.solver_island_builds;
    std::size_t island_count = 0;
    const std::size_t n = bodies_.size();
    if (n == 0 || (active_constraints_.empty() && joints_.empty())) {
        solver_islands_ = {};
        step_statistics_.solver_islands = 0;
        solver_islands_valid_ = true;
        return;
    }

    auto &parent = union_parents_;
    parent.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        parent[i] = static_cast<std::uint32_t>(i);
    auto find_root = [&](std::uint32_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    auto unite = [&](std::uint32_t a, std::uint32_t b) {
        const bool da = bodies_[a]->is_dynamic();
        const bool db = bodies_[b]->is_dynamic();
        if (!da || !db) return;
        const std::uint32_t ra = find_root(a);
        const std::uint32_t rb = find_root(b);
        if (ra != rb) parent[rb] = ra;
    };

    for (std::size_t ci : active_constraints_) {
        const auto &c = constraints_[ci];
        unite(c.body_a, c.body_b);
    }
    for (const auto &j : joints_) {
        if (!j || !j->enabled || !j->a || !j->b) continue;
        unite(j->a->slot, j->b->slot);
    }

    auto &root_to_island = root_islands_;
    root_to_island.assign(n, -1);
    island_counts_.clear();
    auto island_for = [&](std::uint32_t a, std::uint32_t b) -> int {
        const auto rep = bodies_[a]->is_dynamic() ? a : b;
        if (!bodies_[rep]->is_dynamic()) return -1;
        auto &idx = root_to_island[find_root(rep)];
        if (idx < 0) {
            idx = static_cast<int>(island_count++);
            island_counts_.emplace_back();
        }
        return idx;
    };
    auto partition_constraints = [&](auto visit) {
        for (const auto ci : active_constraints_) {
            const auto &c = constraints_[ci];
            const int idx = island_for(c.body_a, c.body_b);
            if (idx >= 0) visit(static_cast<std::size_t>(idx), ci);
        }
    };
    auto partition_joints = [&](auto visit) {
        for (std::size_t ji = 0; ji < joints_.size(); ++ji) {
            const auto &j = joints_[ji];
            if (!j || !j->enabled || !j->a || !j->b) continue;
            const int idx = island_for(j->a->slot, j->b->slot);
            if (idx >= 0) visit(static_cast<std::size_t>(idx), ji);
        }
    };
    auto partition_bodies = [&](auto visit) {
        for (std::size_t i = 0; i < n; ++i) {
            if (!bodies_[i]->is_dynamic()) continue;
            const auto slot = static_cast<std::uint32_t>(i);
            const int idx = root_to_island[find_root(slot)];
            if (idx >= 0) visit(static_cast<std::size_t>(idx), slot);
        }
    };

    // Count, prefix-sum, and fill a shared flat array per kind. Changing the
    // number or order of islands does not discard each island's member buffers.
    partition_constraints([&](auto idx, auto) { ++island_counts_[idx].constraints; });
    partition_joints([&](auto idx, auto) { ++island_counts_[idx].joints; });
    partition_bodies([&](auto idx, auto) { ++island_counts_[idx].bodies; });
    if (solver_island_storage_.size() < island_count) solver_island_storage_.resize(island_count);
    solver_islands_ = std::span{solver_island_storage_}.first(island_count);
    island_body_slots_.resize(n);
    island_constraint_slots_.resize(active_constraints_.size());
    island_joint_slots_.resize(joints_.size());
    IslandCounts offset{};
    for (std::size_t i = 0; i < island_count; ++i) {
        auto &isl = solver_islands_[i];
        auto &count = island_counts_[i];
        isl.bodies = std::span{island_body_slots_}.subspan(offset.bodies, count.bodies);
        isl.constraints = std::span{island_constraint_slots_}.subspan(offset.constraints, count.constraints);
        isl.joints = std::span{island_joint_slots_}.subspan(offset.joints, count.joints);
        offset.bodies += count.bodies;
        offset.constraints += count.constraints;
        offset.joints += count.joints;
        count = {};
        isl.packets.clear();
        isl.packets_valid = false;
        isl.color_builds = 0;
        isl.color_build_ms = 0.0;
    }
    partition_constraints([&](auto i, auto ci) { solver_islands_[i].constraints[island_counts_[i].constraints++] = ci; });
    partition_joints([&](auto i, auto ji) { solver_islands_[i].joints[island_counts_[i].joints++] = ji; });
    partition_bodies([&](auto i, auto slot) { solver_islands_[i].bodies[island_counts_[i].bodies++] = slot; });

    if (config_.prioritize_contacts) {
        for (auto &isl : solver_islands_) {
            std::sort(isl.constraints.begin(), isl.constraints.end(), [&](std::size_t a, std::size_t b) {
                const auto &ca = constraints_[a];
                const auto &cb = constraints_[b];
                float pa = 0.0f, pb = 0.0f;
                for (int k = 0; k < ca.count; ++k) pa = std::max(pa, points_.cold[ca.point_begin + k].penetration);
                for (int k = 0; k < cb.count; ++k) pb = std::max(pb, points_.cold[cb.point_begin + k].penetration);
                return pa > pb;
            });
        }
    }

    step_statistics_.solver_islands = solver_islands_.size();
    solver_islands_valid_ = true;
}

void build_island_packets(SolverIsland &isl) {
    isl.packets.clear();
    isl.color_builds = 0;
    isl.color_build_ms = 0.0;
    if (!config_.simd_contacts && !config_.graph_colored_simd)
        return;
    if (isl.constraints.size() < 2)
        return;

    const auto t0 = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};
    isl.color_builds = 1;

    // Greedy graph coloring by dynamic body slots, grouped by point_count (1..4).
    auto &scheduled = isl.scheduled;
    scheduled.assign(isl.constraints.size(), 0);
    std::size_t remaining = isl.constraints.size();

    while (remaining > 0) {
        // Pick a wave of pairwise-independent constraints with matching point count.
        int target_count = -1;
        std::array<std::size_t, kPacketWidth> wave{};
        std::size_t lane_count = 0;
        for (std::size_t idx = 0; idx < isl.constraints.size() && lane_count < kPacketWidth; ++idx) {
            if (scheduled[idx]) continue;
            const auto &c = constraints_[isl.constraints[idx]];
            if (target_count < 0) target_count = c.count;
            else if (c.count != target_count) continue;

            const bool dyn_a = solver_bodies_[c.body_a].inv_mass > 0.0f;
            const bool dyn_b = solver_bodies_[c.body_b].inv_mass > 0.0f;
            if (std::any_of(wave.begin(), wave.begin() + lane_count, [&](std::size_t ci) {
                const auto &other = constraints_[ci];
                return (dyn_a && (c.body_a == other.body_a || c.body_a == other.body_b)) ||
                       (dyn_b && (c.body_b == other.body_a || c.body_b == other.body_b));
            }))
                continue;
            scheduled[idx] = 1;
            --remaining;
            wave[lane_count++] = isl.constraints[idx];
        }
        if (lane_count == 0) break;

        ContactPacket3D pkt{};
        pkt.lanes = lane_count;
        pkt.point_count = target_count;
        for (std::size_t lane = 0; lane < lane_count; ++lane) {
            const std::size_t ci = wave[lane];
            const auto &c = constraints_[ci];
            pkt.constraint_index[lane] = ci;
            pkt.body_a[lane] = c.body_a;
            pkt.body_b[lane] = c.body_b;
            pkt.normal.x[lane] = c.normal.x; pkt.normal.y[lane] = c.normal.y; pkt.normal.z[lane] = c.normal.z;
            pkt.tangent1.x[lane] = c.tangent1.x; pkt.tangent1.y[lane] = c.tangent1.y; pkt.tangent1.z[lane] = c.tangent1.z;
            pkt.tangent2.x[lane] = c.tangent2.x; pkt.tangent2.y[lane] = c.tangent2.y; pkt.tangent2.z[lane] = c.tangent2.z;
            pkt.friction.v[lane] = c.friction;
            pkt.compact_friction[lane] = float_to_bf16(c.friction);

            const auto &ba = solver_bodies_[c.body_a];
            const auto &bb = solver_bodies_[c.body_b];
            pkt.inv_mass_a.v[lane] = ba.inv_mass;
            pkt.inv_mass_b.v[lane] = bb.inv_mass;
            pkt.ia00.v[lane] = ba.i00; pkt.ia01.v[lane] = ba.i01; pkt.ia02.v[lane] = ba.i02;
            pkt.ia11.v[lane] = ba.i11; pkt.ia12.v[lane] = ba.i12; pkt.ia22.v[lane] = ba.i22;
            pkt.ib00.v[lane] = bb.i00; pkt.ib01.v[lane] = bb.i01; pkt.ib02.v[lane] = bb.i02;
            pkt.ib11.v[lane] = bb.i11; pkt.ib12.v[lane] = bb.i12; pkt.ib22.v[lane] = bb.i22;

            for (int p = 0; p < c.count; ++p) {
                const auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(p)];
                auto &dst = pkt.points[p];
                dst.ra.x[lane] = hp.ra.x; dst.ra.y[lane] = hp.ra.y; dst.ra.z[lane] = hp.ra.z;
                dst.rb.x[lane] = hp.rb.x; dst.rb.y[lane] = hp.rb.y; dst.rb.z[lane] = hp.rb.z;
                dst.normal_mass.v[lane] = hp.normal_mass;
                dst.t1_mass.v[lane] = hp.t1_mass;
                dst.t2_mass.v[lane] = hp.t2_mass;
                dst.bias.v[lane] = hp.bias;
                dst.normal_impulse.v[lane] = hp.normal_impulse;
                dst.t1_impulse.v[lane] = hp.t1_impulse;
                dst.t2_impulse.v[lane] = hp.t2_impulse;
                dst.mass_scale.v[lane] = hp.mass_scale;
                dst.impulse_scale.v[lane] = hp.impulse_scale;
            }
        }
        isl.packets.push_back(pkt);
    }
    isl.packets_valid = true;
    if (config_.detailed_profiling)
        isl.color_build_ms = milliseconds(t0);
}

static void apply_solver_impulse(SolverBody &ba, SolverBody &bb,
                                 const Vec3 &ra, const Vec3 &rb,
                                 const Vec3 &impulse) {
    if (ba.inv_mass > 0.0f) {
        ba.vx -= impulse.x * ba.linear_inv_mass.x;
        ba.vy -= impulse.y * ba.linear_inv_mass.y;
        ba.vz -= impulse.z * ba.linear_inv_mass.z;
        const float tx = ra.y * impulse.z - ra.z * impulse.y;
        const float ty = ra.z * impulse.x - ra.x * impulse.z;
        const float tz = ra.x * impulse.y - ra.y * impulse.x;
        ba.wx -= ba.i00 * tx + ba.i01 * ty + ba.i02 * tz;
        ba.wy -= ba.i01 * tx + ba.i11 * ty + ba.i12 * tz;
        ba.wz -= ba.i02 * tx + ba.i12 * ty + ba.i22 * tz;
    }
    if (bb.inv_mass > 0.0f) {
        bb.vx += impulse.x * bb.linear_inv_mass.x;
        bb.vy += impulse.y * bb.linear_inv_mass.y;
        bb.vz += impulse.z * bb.linear_inv_mass.z;
        const float tx = rb.y * impulse.z - rb.z * impulse.y;
        const float ty = rb.z * impulse.x - rb.x * impulse.z;
        const float tz = rb.x * impulse.y - rb.y * impulse.x;
        bb.wx += bb.i00 * tx + bb.i01 * ty + bb.i02 * tz;
        bb.wy += bb.i01 * tx + bb.i11 * ty + bb.i12 * tz;
        bb.wz += bb.i02 * tx + bb.i12 * ty + bb.i22 * tz;
    }
}

float solve_scalar_constraint(std::size_t ci, bool use_bias) {
    const auto &c = constraints_[ci];
    SolverBody &ba = solver_bodies_[c.body_a];
    SolverBody &bb = solver_bodies_[c.body_b];
    const bool mov_a = ba.inv_mass > 0.0f;
    const bool mov_b = bb.inv_mass > 0.0f;
    Vec3 va{ba.vx, ba.vy, ba.vz}, wa{ba.wx, ba.wy, ba.wz};
    Vec3 vb{bb.vx, bb.vy, bb.vz}, wb{bb.wx, bb.wy, bb.wz};
    const Vec3 normal = c.normal, tangent1 = c.tangent1, tangent2 = c.tangent2;
    const float friction = c.friction;
    float max_dv = 0.0f;

    auto apply_local = [&](const Vec3 &ra, const Vec3 &rb, const Vec3 &impulse) {
        if (mov_a) {
            va.x -= impulse.x * ba.linear_inv_mass.x;
            va.y -= impulse.y * ba.linear_inv_mass.y;
            va.z -= impulse.z * ba.linear_inv_mass.z;
            const float tx = ra.y * impulse.z - ra.z * impulse.y;
            const float ty = ra.z * impulse.x - ra.x * impulse.z;
            const float tz = ra.x * impulse.y - ra.y * impulse.x;
            wa.x -= ba.i00 * tx + ba.i01 * ty + ba.i02 * tz;
            wa.y -= ba.i01 * tx + ba.i11 * ty + ba.i12 * tz;
            wa.z -= ba.i02 * tx + ba.i12 * ty + ba.i22 * tz;
        }
        if (mov_b) {
            vb.x += impulse.x * bb.linear_inv_mass.x;
            vb.y += impulse.y * bb.linear_inv_mass.y;
            vb.z += impulse.z * bb.linear_inv_mass.z;
            const float tx = rb.y * impulse.z - rb.z * impulse.y;
            const float ty = rb.z * impulse.x - rb.x * impulse.z;
            const float tz = rb.x * impulse.y - rb.y * impulse.x;
            wb.x += bb.i00 * tx + bb.i01 * ty + bb.i02 * tz;
            wb.y += bb.i01 * tx + bb.i11 * ty + bb.i12 * tz;
            wb.z += bb.i02 * tx + bb.i12 * ty + bb.i22 * tz;
        }
    };

    if (c.sphere_sphere) {
        // Sphere-sphere normal passes through both centers: ra x n == 0, rb x n == 0.
        auto &hp = points_.hot[c.point_begin];
        const float vn = (vb - va).dot(normal);
        const float bias = use_bias ? hp.bias : 0.0f;
        float dn = -hp.normal_mass * hp.mass_scale * (vn - bias) - hp.impulse_scale * hp.normal_impulse;
        const float old_jn = hp.normal_impulse;
        const float new_jn = std::max(old_jn + dn, 0.0f);
        dn = new_jn - old_jn;
        hp.normal_impulse = new_jn;
        if (dn != 0.0f) {
            const Vec3 imp = normal * dn;
            if (mov_a) {
                va.x -= imp.x * ba.linear_inv_mass.x;
                va.y -= imp.y * ba.linear_inv_mass.y;
                va.z -= imp.z * ba.linear_inv_mass.z;
            }
            if (mov_b) {
                vb.x += imp.x * bb.linear_inv_mass.x;
                vb.y += imp.y * bb.linear_inv_mass.y;
                vb.z += imp.z * bb.linear_inv_mass.z;
            }
            max_dv = std::abs(dn) * (ba.inv_mass + bb.inv_mass);
        }
        if ((new_jn != 0.0f && friction != 0.0f) || hp.t1_impulse != 0.0f || hp.t2_impulse != 0.0f) {
            const Vec3 rv2 = (vb + wb.cross(hp.rb)) - (va + wa.cross(hp.ra));
            const float vt1 = rv2.dot(tangent1);
            const float vt2 = rv2.dot(tangent2);
            float new_jt1 = hp.t1_impulse - hp.t1_mass * vt1;
            float new_jt2 = hp.t2_impulse - hp.t2_mass * vt2;
            const float max_f = friction * new_jn;
            const float f_sq = new_jt1 * new_jt1 + new_jt2 * new_jt2;
            if (f_sq > max_f * max_f) {
                const float scale = max_f / std::max(std::sqrt(f_sq), 1.0e-12f);
                new_jt1 *= scale;
                new_jt2 *= scale;
            }
            const float dt1 = new_jt1 - hp.t1_impulse;
            const float dt2 = new_jt2 - hp.t2_impulse;
            hp.t1_impulse = new_jt1;
            hp.t2_impulse = new_jt2;
            if (dt1 != 0.0f || dt2 != 0.0f)
                apply_local(hp.ra, hp.rb, tangent1 * dt1 + tangent2 * dt2);
        }
    } else {
        for (int k = 0; k < c.count; ++k) {
            auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
            const Vec3 rv = (vb + wb.cross(hp.rb)) - (va + wa.cross(hp.ra));
            const float vn = rv.dot(normal);
            const float bias = use_bias ? hp.bias : 0.0f;
            float dn = -hp.normal_mass * hp.mass_scale * (vn - bias) - hp.impulse_scale * hp.normal_impulse;
            const float old_jn = hp.normal_impulse;
            const float new_jn = std::max(old_jn + dn, 0.0f);
            dn = new_jn - old_jn;
            hp.normal_impulse = new_jn;

            if (dn != 0.0f) {
                apply_local(hp.ra, hp.rb, normal * dn);
                max_dv = std::max(max_dv, std::abs(dn) * (ba.inv_mass + bb.inv_mass));
            }

            if ((new_jn == 0.0f || friction == 0.0f) && hp.t1_impulse == 0.0f && hp.t2_impulse == 0.0f)
                continue;
            const Vec3 rv2 = (vb + wb.cross(hp.rb)) - (va + wa.cross(hp.ra));
            const float vt1 = rv2.dot(tangent1);
            const float vt2 = rv2.dot(tangent2);

            float new_jt1 = hp.t1_impulse - hp.t1_mass * vt1;
            float new_jt2 = hp.t2_impulse - hp.t2_mass * vt2;
            const float max_f = friction * new_jn;
            const float f_sq = new_jt1 * new_jt1 + new_jt2 * new_jt2;
            if (f_sq > max_f * max_f) {
                const float scale = max_f / std::max(std::sqrt(f_sq), 1.0e-12f);
                new_jt1 *= scale;
                new_jt2 *= scale;
            }
            const float dt1 = new_jt1 - hp.t1_impulse;
            const float dt2 = new_jt2 - hp.t2_impulse;
            hp.t1_impulse = new_jt1;
            hp.t2_impulse = new_jt2;

            if (dt1 != 0.0f || dt2 != 0.0f) {
                apply_local(hp.ra, hp.rb, tangent1 * dt1 + tangent2 * dt2);
            }
        }
    }

    if (mov_a) {
        ba.vx = va.x; ba.vy = va.y; ba.vz = va.z;
        ba.wx = wa.x; ba.wy = wa.y; ba.wz = wa.z;
    }
    if (mov_b) {
        bb.vx = vb.x; bb.vy = vb.y; bb.vz = vb.z;
        bb.wx = wb.x; bb.wy = wb.y; bb.wz = wb.z;
    }
    return max_dv;
}

void solve_island_velocities(SolverIsland &isl, float dt, int iterations, bool use_bias, bool warm_start) {
    // Joints operate directly on Body. Without contacts there is no
    // packed state to exchange between iterations, even when interleaved.
    if (isl.constraints.empty()) {
        for (auto ji : isl.joints) joints_[ji]->prepare_velocity(dt);
        for (int iter = 0; iter < iterations; ++iter)
            for (auto ji : isl.joints) joints_[ji]->solve_velocity(dt);
        return;
    }
    // Prepare joints in this island (operates directly on Body velocities).
    if (!isl.joints.empty()) {
        unpack_solver_bodies(isl.bodies);
        for (std::size_t ji : isl.joints)
            joints_[ji]->prepare_velocity(dt);
        for (std::uint32_t bi : isl.bodies) {
            const Body &b = *bodies_[bi];
            solver_bodies_[bi].vx = b.velocity.x;
            solver_bodies_[bi].vy = b.velocity.y;
            solver_bodies_[bi].vz = b.velocity.z;
            solver_bodies_[bi].wx = b.angular_velocity.x;
            solver_bodies_[bi].wy = b.angular_velocity.y;
            solver_bodies_[bi].wz = b.angular_velocity.z;
        }
    }

    // Apply warm-start impulses.
    if (warm_start) {
        for (std::size_t ci : isl.constraints) {
            const auto &c = constraints_[ci];
            SolverBody &ba = solver_bodies_[c.body_a];
            SolverBody &bb = solver_bodies_[c.body_b];
            for (int k = 0; k < c.count; ++k) {
                const auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
                const Vec3 imp = c.normal * hp.normal_impulse +
                                 c.tangent1 * hp.t1_impulse +
                                 c.tangent2 * hp.t2_impulse;
                if (imp.length_squared() > 0.0f)
                    apply_solver_impulse(ba, bb, hp.ra, hp.rb, imp);
            }
        }
    }

    const bool use_packets = (config_.simd_contacts || config_.graph_colored_simd) &&
                             isl.constraints.size() >= 2 && isl.joints.empty() &&
                             // Packets encode scalar inverse mass. Only constrained
                             // islands need the per-axis scalar solver.
                             std::none_of(isl.bodies.begin(), isl.bodies.end(),
                                          [&](auto i) { return bodies_[i]->linear_lock_mask != 0; });
    if (use_packets)
        build_island_packets(isl);

    for (int iter = 0; iter < iterations; ++iter) {
        float max_dv = 0.0f;
        if (use_packets && !isl.packets.empty()) {
            const bool compact = config_.compact_packet_friction && iter > 0 && iter + 1 < iterations;
            for (auto &pkt : isl.packets) {
                max_dv = std::max(max_dv, solve_contact_packet_3d(pkt, solver_bodies_, use_bias, compact));
            }
        } else {
            for (std::size_t ci : isl.constraints) {
                max_dv = std::max(max_dv, solve_scalar_constraint(ci, use_bias));
            }
        }

        if (!isl.joints.empty() && (config_.interleave_joints || iter + 1 == iterations)) {
            unpack_solver_bodies(isl.bodies);
            const int j_iters = config_.interleave_joints ? 1 : iterations;
            for (int ji_pass = 0; ji_pass < j_iters; ++ji_pass) {
                for (std::size_t ji : isl.joints)
                    joints_[ji]->solve_velocity(dt);
            }
            for (std::uint32_t bi : isl.bodies) {
                const Body &b = *bodies_[bi];
                solver_bodies_[bi].vx = b.velocity.x;
                solver_bodies_[bi].vy = b.velocity.y;
                solver_bodies_[bi].vz = b.velocity.z;
                solver_bodies_[bi].wx = b.angular_velocity.x;
                solver_bodies_[bi].wy = b.angular_velocity.y;
                solver_bodies_[bi].wz = b.angular_velocity.z;
            }
        }

        if (config_.velocity_tolerance > 0.0f && max_dv <= config_.velocity_tolerance && isl.joints.empty()) {
            break;
        }
    }

    // Write back packet impulses to ContactPoints for caching / post-solve / adaptive.
    if (use_packets && !isl.packets.empty()) {
        for (const auto &pkt : isl.packets) {
            for (std::size_t lane = 0; lane < pkt.lanes; ++lane) {
                const auto &c = constraints_[pkt.constraint_index[lane]];
                for (int p = 0; p < c.count; ++p) {
                    auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(p)];
                    hp.normal_impulse = pkt.points[p].normal_impulse.v[lane];
                    hp.t1_impulse = pkt.points[p].t1_impulse.v[lane];
                    hp.t2_impulse = pkt.points[p].t2_impulse.v[lane];
                }
            }
        }
    }

    unpack_solver_bodies(isl.bodies);
}

void solve_velocities(float dt, int iterations, bool use_bias, bool warm_start) {
    const auto t0 = detail_clock();
    build_solver_islands();
    if (solver_islands_.empty()) {
        step_statistics_.velocity_ms += milliseconds(t0);
        return;
    }

    if (!active_constraints_.empty()) {
        solver_bodies_.resize(bodies_.size());
        for (const auto &isl : solver_islands_) pack_contact_island(isl);
    }

    // Optional analytic support-load warm-start seeding for cold stacks.
    if (warm_start && config_.adaptive.analytic_load_warmstart) {
        for (auto &isl : solver_islands_)
            apply_analytic_load_warmstart(isl.constraints, isl.bodies, dt);
    }

    const std::size_t num_islands = solver_islands_.size();
    if (config_.parallel_for && num_islands > 1) {
        config_.parallel_for(num_islands, [&](std::size_t idx) {
            solve_island_velocities(solver_islands_[idx], dt, iterations, use_bias, warm_start);
        });
    } else {
        for (std::size_t idx = 0; idx < num_islands; ++idx) {
            solve_island_velocities(solver_islands_[idx], dt, iterations, use_bias, warm_start);
        }
    }

    for (const auto &isl : solver_islands_) {
        step_statistics_.simd_packets += isl.packets.size();
        step_statistics_.color_waves += isl.packets.size();
        step_statistics_.color_builds += isl.color_builds;
        step_statistics_.color_build_ms += isl.color_build_ms;
        step_statistics_.contact_visits += isl.constraints.size() * static_cast<std::size_t>(iterations);
    }
    step_statistics_.iteration_count += static_cast<std::size_t>(iterations);
    step_statistics_.velocity_ms += milliseconds(t0);
}

void solve_positions_subset(std::span<const std::size_t> constraint_indices,
                            std::span<const std::size_t> joint_indices,
                            int iterations) {
    const auto t0 = detail_clock();
    constexpr float kSlop = 0.005f;
    const float relax = std::clamp(config_.position_relaxation, 0.05f, 1.0f);
    const float max_corr = std::max(config_.max_position_correction, 0.01f);

    for (int iter = 0; iter < iterations; ++iter) {
        float max_err = 0.0f;
        for (std::size_t ci : constraint_indices) {
            const auto &c = constraints_[ci];
            Body &a = *c.a;
            Body &b = *c.b;
            const float ima = a.is_dynamic() ? a.inverse_mass : 0.0f;
            const float imb = b.is_dynamic() ? b.inverse_mass : 0.0f;
            if (ima + imb <= 0.0f)
                continue;
            // Fetch inertia only for a correction. All points in a
            // manifold use the tensors from before its first correction.
            Mat3 inv_ia, inv_ib;
            bool have_inertia = false;
            for (int k = 0; k < c.count; ++k) {
                const auto &cp = points_.cold[c.point_begin + static_cast<std::size_t>(k)];
                const Vec3 wa = transform_point(a.transform, cp.local_a);
                const Vec3 wb = transform_point(b.transform, cp.local_b);
                // Re-evaluate penetration along normal using current world poses.
                const float sep = (wb - wa).dot(c.normal) - cp.penetration;
                const float pen = -sep;
                if (pen <= kSlop)
                    continue;

                if (!have_inertia) {
                    inv_ia = cached_inverse_inertia(a);
                    inv_ib = cached_inverse_inertia(b);
                    have_inertia = true;
                }
                const float corr = std::min((pen - kSlop) * relax, max_corr);
                if (corr >= max_corr)
                    ++step_statistics_.position_clamps;
                max_err = std::max(max_err, pen);
                step_statistics_.max_correction = std::max(step_statistics_.max_correction, corr);
                ++step_statistics_.position_corrections;

                const Vec3 mid = (wa + wb) * 0.5f;
                const Vec3 ra = mid - a.center_of_mass();
                const Vec3 rb = mid - b.center_of_mass();
                const Vec3 ran = ra.cross(c.normal);
                const Vec3 rbn = rb.cross(c.normal);
                const float denom = a.directional_mass(c.normal, ima) + b.directional_mass(c.normal, imb)
                                  + ran.dot(inv_ia * ran) + rbn.dot(inv_ib * rbn);
                if (denom <= 1.0e-12f)
                    continue;

                const Transform before_a = a.transform, before_b = b.transform;
                const float lambda = corr / denom;
                const Vec3 impulse = c.normal * lambda;
                if (ima > 0.0f) {
                    a.transform.position -= a.project_linear(impulse) * ima;
                    const Vec3 dw = inv_ia * ra.cross(impulse);
                    const float mag = dw.length();
                    if (mag > 1.0e-7f)
                        a.rotate_by(Quat::from_axis_angle(dw / mag, -mag));
                }
                if (imb > 0.0f) {
                    b.transform.position += b.project_linear(impulse) * imb;
                    const Vec3 dw = inv_ib * rb.cross(impulse);
                    const float mag = dw.length();
                    if (mag > 1.0e-7f)
                        b.rotate_by(Quat::from_axis_angle(dw / mag, mag));
                }
                if (ima > 0) guard_projection(a, before_a, &b);
                if (imb > 0) guard_projection(b, before_b, &a);
            }
        }
        for (std::size_t ji : joint_indices) {
            if (!joints_[ji]) continue;
            auto &j = *joints_[ji];
            if (!j.enabled || !j.a || !j.b) continue;
            const Transform before_a = j.a->transform, before_b = j.b->transform;
            max_err = std::max(max_err, j.solve_position());
            if (j.a->is_dynamic()) guard_projection(*j.a, before_a, j.b);
            if (j.b->is_dynamic()) guard_projection(*j.b, before_b, j.a);
        }
        if (max_err <= kSlop)
            break;
    }
    step_statistics_.position_ms += milliseconds(t0);
}

void solve_positions(int iterations) {
    if (iterations <= 0)
        return;
    auto &all_joints = position_joints_;
    all_joints.resize(joints_.size());
    for (std::size_t i = 0; i < joints_.size(); ++i)
        all_joints[i] = i;
    solve_positions_subset(active_constraints_, all_joints, iterations);
}

#endif
