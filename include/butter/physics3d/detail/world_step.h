#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

void integrate_velocities(float dt) {
    for (auto &bp : bodies_) {
        Body &b = *bp;
        if (b.type != BodyType::Dynamic || b.sleeping || b.inverse_mass <= 0.0f)
            continue;
        any_dynamic_awake_this_step_ = true;
        if (b.gravity_enabled)
            b.velocity += config_.gravity * dt;
        b.velocity += b.force * (b.inverse_mass * dt);
        b.angular_velocity += (b.world_inverse_inertia_tensor() * b.torque) * dt;
        if (b.linear_damping > 0.0f)
            b.velocity *= 1.0f / (1.0f + b.linear_damping * dt);
        if (b.angular_damping > 0.0f)
            b.angular_velocity *= 1.0f / (1.0f + b.angular_damping * dt);
        if (b.fixed_rotation)
            b.angular_velocity = {};
    }
}

void clear_forces() {
    for (auto &bp : bodies_) {
        bp->force = {};
        bp->torque = {};
    }
}

void integrate_body_position(Body &b, float dt) {
    if (b.type == BodyType::Static || b.sleeping)
        return;
    b.transform.position += b.velocity * dt;
    const float w_len = b.angular_velocity.length();
    if (!b.fixed_rotation && w_len > 1.0e-7f) {
        b.rotate_by(Quat::from_axis_angle(b.angular_velocity / w_len, w_len * dt));
    }
    step_statistics_.max_speed = std::max(step_statistics_.max_speed, b.velocity.length());
    step_statistics_.max_angular_speed = std::max(step_statistics_.max_angular_speed, w_len);
}

void integrate_positions(float dt) {
    for (auto &bp : bodies_)
        integrate_body_position(*bp, dt);
}

struct PendingCcdHit {
    std::size_t i, j;
    Vec3 normal, point;
    float friction, restitution;
};

struct CcdWorkspace {
    std::vector<std::size_t> movers;
    std::vector<AABB> swept_bounds;
    std::vector<std::uint8_t> is_mover;
    std::vector<std::size_t> visited_by;
    std::vector<PendingCcdHit> batch_hits;
    std::vector<std::uint8_t> held;
} ccd_workspace_;

// Event-driven global time-ordered 3D CCD loop:
// Advances all bodies synchronously to each earliest TOI within `max_substeps`,
// handling multi-bounce remaining time, kinematic obstacles shared by multiple
// bullets, and crossing dynamic trajectories under broadphase.
bool advance_positions_with_ccd(float dt) {
    const std::size_t n = bodies_.size();
    if (!config_.ccd.enabled || n == 0) {
        integrate_positions(dt);
        return false;
    }
    const auto t0 = detail_clock();

    auto body_swept_aabb = [&](std::size_t idx, float step_dt) -> AABB {
        const Body &b = *bodies_[idx];
        const Transform start = b.transform;
        const bool moves = (b.type != BodyType::Static && !b.sleeping);
        const Vec3 disp = moves ? (b.velocity * step_dt) : Vec3{};
        const float w_len = moves ? b.angular_velocity.length() : 0.0f;
        const Quat end_rot =
            (moves && !b.fixed_rotation && w_len > 1.0e-7f)
                ? (Quat::from_axis_angle(b.angular_velocity / w_len, w_len * step_dt) * start.rotation).normalized()
                : start.rotation;
        const Transform end{start.position + disp, end_rot};
        AABB box = AABB::empty();
        if (b.use_default_shape) {
            if (!b.trigger) {
                box = merged(compute_aabb(b.shape, start), compute_aabb(b.shape, end));
            }
        } else {
            for (const auto &f : b.fixtures) {
                if (!f || f->trigger) continue;
                box.encapsulate(compute_aabb(f->shape, compose_transform(start, f->local)));
                box.encapsulate(compute_aabb(f->shape, compose_transform(end, f->local)));
            }
        }
        return box;
    };

    // A stationary (even sleeping) bullet is eligible when another body moves into it.
    auto ccd_eligible = [&](const Body &b) {
        return b.type == BodyType::Dynamic && b.inverse_mass > 0.0f &&
               (!config_.ccd.bullets_only || b.bullet);
    };
    if (std::none_of(bodies_.begin(), bodies_.end(), [&](const auto &p) { return ccd_eligible(*p); })) {
        integrate_positions(dt);
        return false;
    }

    float remaining = dt;
    const int max_sub = std::max(1, config_.ccd.max_substeps);

    auto &[movers, swept_bounds, is_mover, visited_by, batch_hits, held] = ccd_workspace_;
    swept_bounds.resize(n);
    is_mover.resize(n);
    held.assign(n, 0);

    // After the impulse budget is spent, each further TOI holds its moving
    // endpoints at contact. Other trajectories are rechecked against those poses.
    int resolved_times = 0;
    bool window_limited = false;
    auto advance_unheld = [&](float interval) {
        for (std::size_t i = 0; i < n; ++i)
            if (!held[i])
                integrate_body_position(*bodies_[i], interval);
    };
    while (remaining > 0.0f) {
        movers.clear();
        std::fill(is_mover.begin(), is_mover.end(), 0);
        AABB mover_centers = AABB::empty();
        for (std::size_t i = 0; i < n; ++i) {
            const Body &b = *bodies_[i];
            if (held[i] || b.type == BodyType::Static || b.sleeping)
                continue;
            if (b.velocity == Vec3{} && (b.fixed_rotation || b.angular_velocity == Vec3{}))
                continue;
            const AABB sb = body_swept_aabb(i, remaining);
            if (!valid(sb)) continue;
            swept_bounds[i] = sb;
            is_mover[i] = 1;
            movers.push_back(i);
            mover_centers.encapsulate(sb.center());
        }

        if (movers.empty()) {
            advance_unheld(remaining); // Trigger-only bodies also integrate.
            break;
        }
        // The previous integration window or position solve may have moved a
        // body even when this is the first TOI search in the current window.
        if (config_.enable_broadphase)
            sync_broadphase(false);

        constexpr float kSimultaneousTol = 1.0e-5f;
        float earliest = 1.0f;
        batch_hits.clear();

        auto make_end_transform = [&](const Body &b) -> Transform {
            if (held[b.slot] || b.type == BodyType::Static || b.sleeping)
                return b.transform;
            const float w_len = b.angular_velocity.length();
            const Quat end_rot =
                (!b.fixed_rotation && w_len > 1.0e-7f)
                    ? (Quat::from_axis_angle(b.angular_velocity / w_len, w_len * remaining) * b.transform.rotation).normalized()
                    : b.transform.rotation;
            return {b.transform.position + b.velocity * remaining, end_rot};
        };

        auto test_pair = [&](std::size_t ia, std::size_t ib) {
            Body &ba = *bodies_[ia];
            Body &bb = *bodies_[ib];
            if (!ccd_eligible(ba) && !ccd_eligible(bb))
                return;
            if ((ba.use_default_shape && ba.trigger) || (bb.use_default_shape && bb.trigger))
                return;
            if (!joint_collision_allowed(&ba, &bb))
                return;

            const Transform a_end = make_end_transform(ba);
            const Transform b_end = make_end_transform(bb);
            const float rad_a = ia < body_radius_.size() ? body_radius_[ia] : bounding_radius(ba.shape);
            const float rad_b = ib < body_radius_.size() ? body_radius_[ib] : bounding_radius(bb.shape);

            auto test_fixtures = [&](const Shape &sa, const Transform &fa_local,
                                     std::uint32_t ga, std::uint32_t ma, const Fixture *fa_ptr,
                                     const Shape &sb, const Transform &fb_local,
                                     std::uint32_t gb, std::uint32_t mb, const Fixture *fb_ptr) {
                if ((ma & gb) == 0 || (mb & ga) == 0) return;
                if (contact_filter && fa_ptr && fb_ptr && !contact_filter(*fa_ptr, *fb_ptr)) return;
                ++ccd_statistics_.sweeps;
                const SweepHit sh = sweep_shapes(
                    ShapeSweep{&sa, compose_transform(ba.transform, fa_local), compose_transform(a_end, fa_local), rad_a},
                    ShapeSweep{&sb, compose_transform(bb.transform, fb_local), compose_transform(b_end, fb_local), rad_b},
                    config_.ccd);
                if (!sh.hit || sh.fraction > earliest + kSimultaneousTol)
                    return;

                if (sh.fraction == 0.0f) {
                    // Angular bounds used by conservative advancement can be
                    // positive even while these two contact points separate.
                    auto velocity_at_hit = [&](std::size_t slot, const Body &body) -> Vec3 {
                        if (!is_mover[slot]) return {};
                        return body.velocity + body.angular_velocity.cross(sh.point - body.center_of_mass());
                    };
                    const Vec3 relative = velocity_at_hit(ia, ba) - velocity_at_hit(ib, bb);
                    if (relative.dot(sh.normal) <= 0.0f)
                        return;
                }

                const Material &mat_a = fa_ptr ? fa_ptr->material : ba.material;
                const Material &mat_b = fb_ptr ? fb_ptr->material : bb.material;
                float pair_friction = std::sqrt(std::max(0.0f, mat_a.friction * mat_b.friction));
                float pair_restitution = std::max(mat_a.restitution, mat_b.restitution);
                if (on_pre_solve) {
                    PreSolveContact pre{};
                    pre.body_a = &ba;
                    pre.body_b = &bb;
                    pre.fixture_a = const_cast<Fixture *>(fa_ptr);
                    pre.fixture_b = const_cast<Fixture *>(fb_ptr);
                    pre.normal = sh.normal;
                    pre.point = sh.point;
                    pre.separation = 0.0f;
                    pre.friction = pair_friction;
                    pre.restitution = pair_restitution;
                    pre.enabled = true;
                    on_pre_solve(pre);
                    if (!pre.enabled)
                        return;
                    pair_friction = std::max(0.0f, pre.friction);
                    pair_restitution = std::clamp(pre.restitution, 0.0f, 1.0f);
                }
                if (sh.fraction + kSimultaneousTol < earliest) {
                    earliest = sh.fraction;
                    batch_hits.clear();
                } else {
                    earliest = std::min(earliest, sh.fraction);
                }
                batch_hits.push_back({ia, ib, sh.normal, sh.point, pair_friction, pair_restitution});
            };

            if (ba.use_default_shape && bb.use_default_shape) {
                test_fixtures(ba.shape, Transform::identity(), ba.collision_group, ba.collision_mask, nullptr,
                              bb.shape, Transform::identity(), bb.collision_group, bb.collision_mask, nullptr);
            } else if (ba.use_default_shape) {
                for (const auto &fb : bb.fixtures) {
                    if (!fb || fb->trigger) continue;
                    test_fixtures(ba.shape, Transform::identity(), ba.collision_group, ba.collision_mask, nullptr,
                                  fb->shape, fb->local, fb->collision_group, fb->collision_mask, fb.get());
                }
            } else if (bb.use_default_shape) {
                for (const auto &fa : ba.fixtures) {
                    if (!fa || fa->trigger) continue;
                    test_fixtures(fa->shape, fa->local, fa->collision_group, fa->collision_mask, fa.get(),
                                  bb.shape, Transform::identity(), bb.collision_group, bb.collision_mask, nullptr);
                }
            } else {
                for (const auto &fa : ba.fixtures) {
                    if (!fa || fa->trigger) continue;
                    for (const auto &fb : bb.fixtures) {
                        if (!fb || fb->trigger) continue;
                        test_fixtures(fa->shape, fa->local, fa->collision_group, fa->collision_mask, fa.get(),
                                      fb->shape, fb->local, fb->collision_group, fb->collision_mask, fb.get());
                    }
                }
            }
        };

        // Sweep the axis with the widest center spread. Inclusive endpoints
        // retain touching boxes. Slot order keeps callback A/B ordering stable.
        const Vec3 spread = mover_centers.extents();
        std::size_t axis = spread.y > spread.x ? 1 : 0;
        if (spread.z > spread[axis]) axis = 2;
        if (config_.enable_broadphase) {
            std::sort(movers.begin(), movers.end(), [&](std::size_t a, std::size_t b) {
                const float lo_a = swept_bounds[a].min[axis];
                const float lo_b = swept_bounds[b].min[axis];
                return lo_a == lo_b ? a < b : lo_a < lo_b;
            });
        }
        for (std::size_t mi = 0; mi < movers.size(); ++mi) {
            const std::size_t ia = movers[mi];
            for (std::size_t mj = mi + 1; mj < movers.size(); ++mj) {
                const std::size_t ib = movers[mj];
                if (config_.enable_broadphase && swept_bounds[ib].min[axis] > swept_bounds[ia].max[axis]) {
                    ++ccd_statistics_.fast_rejections;
                    break;
                }
                if (swept_bounds[ia].overlaps(swept_bounds[ib]))
                    test_pair(std::min(ia, ib), std::max(ia, ib));
                else
                    ++ccd_statistics_.fast_rejections;
            }
        }

        // 2. Mover-vs-Stationary (static + sleeping + zero-velocity) via broadphase tree or full scan.
        // Includes kinematic movers sweeping into stationary/sleeping dynamic bodies.
        if (config_.enable_broadphase)
            visited_by.assign(n, n);
        for (std::size_t ia : movers) {
            if (config_.enable_broadphase) {
                tree_.query(swept_bounds[ia], [&](std::uint32_t pid) {
                    const std::size_t ib = proxies_[pid].body;
                    if (ib >= n || is_mover[ib] || visited_by[ib] == ia) return;
                    visited_by[ib] = ia;
                    test_pair(ia, ib);
                });
            } else {
                for (std::size_t ib = 0; ib < n; ++ib) {
                    if (ib == ia || is_mover[ib]) continue;
                    test_pair(ia, ib);
                }
            }
        }

        if (batch_hits.empty() || earliest >= 1.0f) {
            // No more hits in remaining window: advance all bodies synchronously to end of step.
            advance_unheld(remaining);
            break;
        }

        // Advance ALL bodies synchronously to the global earliest TOI.
        const float safe_t = std::max(0.0f, earliest);
        const float toi_dt = remaining * safe_t;
        if (toi_dt > 0.0f)
            advance_unheld(toi_dt);
        remaining -= toi_dt;
        if (resolved_times == max_sub) {
            if (!window_limited) {
                ccd_statistics_.advanced_time = std::max(0.0f, ccd_statistics_.advanced_time - remaining);
                ccd_statistics_.limited = true;
                window_limited = true;
            }
            for (const PendingCcdHit &hit : batch_hits) {
                if (is_mover[hit.i]) held[hit.i] = 1;
                if (is_mover[hit.j]) held[hit.j] = 1;
            }
            continue;
        }

        // Resolve ALL simultaneous hits at this TOI timestamp in one batch.
        for (const auto &h : batch_hits) {
            Body &ba = *bodies_[h.i];
            Body &bb = *bodies_[h.j];
            const bool a_dyn = (ba.type == BodyType::Dynamic && ba.inverse_mass > 0.0f);
            const bool b_dyn = (bb.type == BodyType::Dynamic && bb.inverse_mass > 0.0f);
            if (a_dyn && ba.sleeping) ba.wake();
            if (b_dyn && bb.sleeping) bb.wake();

            const Vec3 ra = h.point - ba.center_of_mass();
            const Vec3 rb = h.point - bb.center_of_mass();
            const Vec3 va = ba.velocity + ba.angular_velocity.cross(ra);
            const Vec3 vb = bb.velocity + bb.angular_velocity.cross(rb);
            const Vec3 rel_v = va - vb; // h.normal points from A to B; >0 is approaching.
            const float vn = rel_v.dot(h.normal);
            if (vn <= 0.0f)
                continue;

            const Mat3 inv_ia = a_dyn ? ba.world_inverse_inertia_tensor() : Mat3::zero();
            const Mat3 inv_ib = b_dyn ? bb.world_inverse_inertia_tensor() : Mat3::zero();
            const float ima = a_dyn ? ba.inverse_mass : 0.0f;
            const float imb = b_dyn ? bb.inverse_mass : 0.0f;
            const Vec3 ra_n = ra.cross(h.normal);
            const Vec3 rb_n = rb.cross(h.normal);
            const float kn = ima + imb + ra_n.dot(inv_ia * ra_n) + rb_n.dot(inv_ib * rb_n);
            if (kn <= 1.0e-12f)
                continue;

            const float jn = (1.0f + h.restitution) * vn / kn;
            const Vec3 pn = h.normal * jn;
            if (a_dyn) {
                ba.velocity -= pn * ima;
                ba.angular_velocity -= inv_ia * ra.cross(pn);
            }
            if (b_dyn) {
                bb.velocity += pn * imb;
                bb.angular_velocity += inv_ib * rb.cross(pn);
            }
            if (h.friction > 0.0f) {
                const Vec3 rv_after = (ba.velocity + ba.angular_velocity.cross(ra)) -
                                      (bb.velocity + bb.angular_velocity.cross(rb));
                Vec3 tang = rv_after - h.normal * rv_after.dot(h.normal);
                const float t_len = tang.length();
                if (t_len > 1.0e-6f) {
                    tang /= t_len;
                    const Vec3 ra_t = ra.cross(tang);
                    const Vec3 rb_t = rb.cross(tang);
                    const float kt = ima + imb + ra_t.dot(inv_ia * ra_t) + rb_t.dot(inv_ib * rb_t);
                    if (kt > 1.0e-12f) {
                        const float jt = std::clamp(t_len / kt, 0.0f, h.friction * jn);
                        const Vec3 pt = tang * jt;
                        if (a_dyn) {
                            ba.velocity -= pt * ima;
                            ba.angular_velocity -= inv_ia * ra.cross(pt);
                        }
                        if (b_dyn) {
                            bb.velocity += pt * imb;
                            bb.angular_velocity += inv_ib * rb.cross(pt);
                        }
                    }
                }
            }
            ++ccd_statistics_.toi_hits;
        }

        ++resolved_times;
        ++ccd_statistics_.substeps;
    }

    step_statistics_.ccd_ms += milliseconds(t0);
    return resolved_times > 0;
}

int resolved_position_iterations(bool lightweight) const {
    if (config_.position_iterations > 0)
        return config_.position_iterations;
    if (config_.position_iterations == 0)
        return 2;
    return lightweight ? 3 : 4;
}

void advance(float dt, bool first_window, bool last_window) {
    integrate_velocities(dt);
    build_contacts(dt, last_window);

    if (config_.solver_mode == SolverMode::PBD) {
        integrate_positions(dt);
        solve_positions(resolved_position_iterations(false));
        solve_velocities(dt, std::max(1, config_.solver_iterations / 2), false, false);
        return;
    }

    solve_velocities(dt, config_.solver_iterations, true, true);

    if (advance_positions_with_ccd(dt)) {
        ++step_statistics_.toi_refresh_windows;
        build_contacts(dt, last_window);
    }

    if (config_.contact_hertz <= 0.0f) {
        solve_positions(resolved_position_iterations(false));
    } else {
        const int relax = config_.relaxation_iterations > 0 ? config_.relaxation_iterations : 1;
        solve_velocities(dt, relax, false, false);
    }
    (void)first_window;
}

void advance_lightweight(float dt, int substeps) {
    const float h = dt / static_cast<float>(substeps);
    build_contacts(h, true);
    const int vel_iters = std::max(1, config_.solver_iterations);
    const int pos_iters = resolved_position_iterations(true);
    const int relax_iters = config_.relaxation_iterations > 0 ? config_.relaxation_iterations : 1;

    for (int s = 0; s < substeps; ++s) {
        integrate_velocities(h);
        if (s > 0) {
            // Re-project local contact points into current poses without redoing broad/narrow phase.
            for (auto &c : constraints_) {
                if (!c.active) continue;
                const Body &a = *c.a;
                const Body &b = *c.b;
                const Vec3 com_a = a.center_of_mass();
                const Vec3 com_b = b.center_of_mass();
                for (int k = 0; k < c.count; ++k) {
                    auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
                    const auto &cp = points_.cold[c.point_begin + static_cast<std::size_t>(k)];
                    const Vec3 wa = transform_point(a.transform, cp.local_a);
                    const Vec3 wb = transform_point(b.transform, cp.local_b);
                    const Vec3 mid = (wa + wb) * 0.5f;
                    hp.ra = mid - com_a;
                    hp.rb = mid - com_b;
                }
            }
        }
        solve_velocities(h, vel_iters, true, s == 0);
        advance_positions_with_ccd(h);
        if (config_.contact_hertz > 0.0f) {
            solve_velocities(h, relax_iters, false, false);
        } else {
            solve_positions(pos_iters);
        }
    }
}

void update_sleep() {
    const std::size_t n = bodies_.size();
    if (n == 0) {
        all_sleeping_ = true;
        return;
    }

    constexpr float kLinSleepSq = 0.05f * 0.05f;
    constexpr float kAngSleepSq = 0.05f * 0.05f;
    constexpr int kSleepFrames = 30;

    // Build connectivity across ALL bodies (including sleeping) via constraints + joints.
    std::vector<std::uint32_t> parent(n);
    for (std::size_t i = 0; i < n; ++i)
        parent[i] = static_cast<std::uint32_t>(i);
    auto find_root = [&](std::uint32_t x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    auto unite = [&](std::uint32_t a, std::uint32_t b) {
        if (bodies_[a]->type != BodyType::Dynamic || bodies_[b]->type != BodyType::Dynamic)
            return;
        const std::uint32_t ra = find_root(a);
        const std::uint32_t rb = find_root(b);
        if (ra != rb) parent[rb] = ra;
    };
    for (const auto &c : constraints_)
        unite(c.body_a, c.body_b);
    for (const auto &j : joints_)
        if (j && j->enabled && j->a && j->b)
            unite(j->a->slot, j->b->slot);

    std::vector<std::vector<std::uint32_t>> groups(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (bodies_[i]->type == BodyType::Dynamic)
            groups[find_root(static_cast<std::uint32_t>(i))].push_back(static_cast<std::uint32_t>(i));
    }

    std::size_t awake_count = 0;
    std::size_t sleep_groups = 0;
    std::size_t moving_groups = 0;

    for (auto &grp : groups) {
        if (grp.empty()) continue;
        bool any_awake = false;
        bool all_quiet = true;
        int min_counter = kSleepFrames;

        for (std::uint32_t bi : grp) {
            Body &b = *bodies_[bi];
            if (!b.sleeping) any_awake = true;
            const bool quiet = b.velocity.length_squared() <= kLinSleepSq &&
                               b.angular_velocity.length_squared() <= kAngSleepSq &&
                               b.force.length_squared() == 0.0f &&
                               b.torque.length_squared() == 0.0f;
            if (!quiet) {
                all_quiet = false;
                b.sleep_counter = 0;
            } else {
                if (!b.sleeping) ++b.sleep_counter;
                min_counter = std::min(min_counter, b.sleep_counter);
            }
        }

        if (!all_quiet) {
            ++moving_groups;
            for (std::uint32_t bi : grp) {
                bodies_[bi]->sleeping = false;
                bodies_[bi]->sleep_counter = 0;
                ++awake_count;
            }
        } else if (any_awake && min_counter >= kSleepFrames) {
            ++sleep_groups;
            for (std::uint32_t bi : grp) {
                bodies_[bi]->sleeping = true;
                bodies_[bi]->velocity = {};
                bodies_[bi]->angular_velocity = {};
            }
        } else if (!any_awake) {
            ++sleep_groups;
        } else {
            ++step_statistics_.settling_groups;
            awake_count += grp.size();
        }
    }

    step_statistics_.awake_bodies = awake_count;
    step_statistics_.sleep_groups = sleep_groups;
    step_statistics_.moving_groups = moving_groups;
    cached_sleep_groups_ = sleep_groups;
    sleep_body_count_ = bodies_.size();
    sleep_constraint_count_ = constraints_.size();
    sleep_joint_count_ = joints_.size();
    all_sleeping_ = (awake_count == 0);
}

#endif
