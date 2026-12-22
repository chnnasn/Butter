#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

void integrate_body_velocity(Body &b, float dt) {
    if (b.is_kinematic() && b.linear_lock_mask)
        b.velocity = b.project_linear(b.velocity);
    if (b.type != BodyType::Dynamic || b.sleeping || b.inverse_mass <= 0.0f)
        return;
    any_dynamic_awake_this_step_ = true;
    if (b.gravity_enabled)
        b.velocity += config_.gravity * dt;
    b.velocity += b.force * (b.inverse_mass * dt);
    if (b.linear_lock_mask) b.velocity = b.project_linear(b.velocity);
    if (b.torque != Vec3{})
        b.angular_velocity += (cached_inverse_inertia(b) * b.torque) * dt;
    // One backward Euler Newton step in the body frame for I*w' + w x (I*w) = 0.
    if (!b.fixed_rotation && !b.angular_lock_mask && b.angular_velocity.length_squared() > 0.0f) {
        const Quat q = b.transform.rotation;
        const Vec3 w = quat_inv_rotate(q, b.angular_velocity);
        const Vec3 momentum = b.inertia * w;
        const Vec3 residual = w.cross(momentum) * dt;
        if (residual.length_squared() > 0.0f) {
            const Mat3 derivative = mat3_add(joint_detail::skew(w) * b.inertia,
                                             mat3_scale(joint_detail::skew(momentum), -1.0f));
            const Mat3 jacobian = mat3_add(b.inertia, mat3_scale(derivative, dt));
            b.angular_velocity -= quat_rotate(q, mat3_inverse(jacobian) * residual);
        }
    }
    if (b.linear_damping > 0.0f)
        b.velocity *= 1.0f / (1.0f + b.linear_damping * dt);
    if (b.angular_damping > 0.0f)
        b.angular_velocity *= 1.0f / (1.0f + b.angular_damping * dt);
    if (b.fixed_rotation)
        b.angular_velocity = {};
}

void integrate_velocities(float dt) {
    if (nonstatic_slots_valid_) {
        for (std::size_t i : nonstatic_slots_)
            integrate_body_velocity(*bodies_[i], dt);
        return;
    }
    for (auto &bp : bodies_)
        integrate_body_velocity(*bp, dt);
}

void clear_forces() {
    if (nonstatic_slots_valid_) {
        for (std::size_t i : nonstatic_slots_) {
            bodies_[i]->force = {};
            bodies_[i]->torque = {};
        }
        return;
    }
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
    if (nonstatic_slots_valid_) {
        for (std::size_t i : nonstatic_slots_)
            integrate_body_position(*bodies_[i], dt);
        return;
    }
    for (auto &bp : bodies_)
        integrate_body_position(*bp, dt);
}

// Clip a solver projection before it crosses a separate solid static fixture.
void guard_projection(Body &body, const Transform &before, const Body *exclude = nullptr) {
    if (!config_.ccd.enabled || (config_.ccd.bullets_only && !body.bullet) ||
        !body.is_dynamic() || same_transform(before, body.transform))
        return;
    const Transform after = body.transform;
    float fraction = 1.0f;
    auto visit_shapes = [](const Body &b, auto &&fn) {
        if (b.use_default_shape) {
            if (!b.trigger) fn(b.shape, Transform::identity(), b.collision_group, b.collision_mask, nullptr);
        } else {
            for (const auto &f : b.fixtures)
                if (f && !f->trigger) fn(f->shape, f->local, f->collision_group, f->collision_mask, f.get());
        }
    };
    visit_shapes(body, [&](const Shape &shape, const Transform &local, auto group, auto mask, const Fixture *fixture) {
        const float radius = bounding_radius(shape) + local.position.length();
        const ShapeSweep projection{&shape, before, after, radius, local};
        AABB bounds = merged(compute_aabb(shape, projection.evaluate(0)), compute_aabb(shape, projection.evaluate(1)));
        bounds = bounds.expanded(quat_angle_between(before.rotation, after.rotation) * radius);
        auto check = [&](const Body &other) {
            if (!other.is_static() || &other == exclude || !joint_collision_allowed(&body, &other)) return;
            visit_shapes(other, [&](const Shape &obstacle, const Transform &offset, auto g, auto m, const Fixture *f) {
                if (!(mask & g) || !(m & group) || (contact_filter && fixture && f && !contact_filter(*fixture, *f)))
                    return;
                const Transform pose = compose_transform(other.transform, offset);
                const auto hit = sweep_shapes(projection, {&obstacle, pose, pose, 0}, config_.ccd);
                if (hit.nonconvergent) fraction = std::min(fraction, hit.safe_fraction);
                if (hit.hit && (hit.fraction > 0 ||
                    (projection.end.position - projection.start.position).dot(hit.normal) > 0))
                    fraction = std::min(fraction, hit.fraction);
            });
        };
        if (config_.enable_broadphase) {
            tree_.query(bounds, [&](std::uint32_t pid) { check(*bodies_[proxies_[pid].body]); });
        } else {
            for (const auto &other : bodies_) check(*other);
        }
    });
    if (fraction < 1.0f) {
        body.transform = {before.position + (after.position - before.position) * fraction,
                          Quat::slerp(before.rotation, after.rotation, fraction).normalized()};
    }
}

struct PendingCcdHit {
    std::size_t i, j;
    Vec3 normal, point;
    float friction, restitution;
    bool unresolved;
};

struct CcdWorkspace {
    std::vector<std::size_t> movers;
    std::vector<AABB> swept_bounds;
    std::vector<std::uint8_t> is_mover;
    std::vector<PendingCcdHit> batch_hits;
    std::vector<std::uint8_t> held;
} ccd_workspace_;

std::vector<std::size_t> ccd_members_, ccd_visit_stamp_;
std::size_t ccd_query_serial_{};
// Sparse static environments are cheaper to scan than a tree containing many movers.
std::array<std::pair<std::size_t, AABB>, 4> ccd_static_proxies_{};
std::size_t ccd_static_count_{};
std::vector<AABB> ccd_reach_;

static float solid_radius(const Body &body) {
    if (body.use_default_shape)
        return body.trigger ? 0.0f : bounding_radius(body.shape);
    float radius = 0.0f;
    for (const auto &fixture : body.fixtures)
        if (fixture && !fixture->trigger)
            radius = std::max(radius, fixture->local.position.length() + bounding_radius(fixture->shape));
    return radius;
}

AABB body_swept_aabb(std::size_t idx, float step_dt) const {
    const Body &b = *bodies_[idx];
    const Transform start = b.transform;
    const bool moves = (b.type != BodyType::Static && !b.sleeping);
    const Vec3 disp = moves ? (b.velocity * step_dt) : Vec3{};
    const float w_len = moves ? b.angular_velocity.length() : 0.0f;
    if (step_dt == 0 || b.fixed_rotation || w_len <= 1.0e-7f) {
        AABB box = AABB::empty();
        if (b.use_default_shape) {
            if (!b.trigger) box = compute_aabb(b.shape, start);
        } else {
            for (const auto &f : b.fixtures)
                if (f && !f->trigger)
                    box.encapsulate(compute_aabb(f->shape, compose_transform(start, f->local)));
        }
        if (valid(box)) {
            box.min += Vec3{}.component_min(disp);
            box.max += Vec3{}.component_max(disp);
        }
        return box;
    }
    const Quat end_rot =
        (moves && !b.fixed_rotation && w_len > 1.0e-7f)
            ? (Quat::from_axis_angle(b.angular_velocity / w_len, w_len * step_dt) * start.rotation).normalized()
            : start.rotation;
    const Transform end{b.center_of_mass() + disp - quat_rotate(end_rot, b.local_center), end_rot};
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
    if (valid(box) && w_len > 0 && !b.fixed_rotation)
        box = box.expanded(std::min(w_len * step_dt, 2.0f) * (solid_radius(b) + b.local_center.length()));
    return box;
}

// A moving body can strike a sleeping bullet.
bool ccd_eligible(const Body &b) const {
    return b.type == BodyType::Dynamic && b.inverse_mass > 0.0f &&
           (!config_.ccd.bullets_only || b.bullet);
}

bool advance_positions_with_ccd(float dt) {
    const std::size_t n = bodies_.size();
    if (!config_.ccd.enabled || n == 0) {
        integrate_positions(dt);
        return false;
    }
    const auto t0 = detail_clock();

    bool any_ccd_eligible = false;
    if (nonstatic_slots_valid_) {
        for (std::size_t i : nonstatic_slots_) {
            if (ccd_eligible(*bodies_[i])) { any_ccd_eligible = true; break; }
        }
    } else {
        any_ccd_eligible = std::any_of(bodies_.begin(), bodies_.end(),
                                       [&](const auto &p) { return ccd_eligible(*p); });
    }
    if (!any_ccd_eligible) {
        integrate_positions(dt);
        return false;
    }

    ccd_static_count_ = 0;
    ccd_members_.clear();
    ccd_reach_.resize(n);
    AABB centers = AABB::empty();
    double energy2 = 0.0;
    bool partition = config_.enable_broadphase && !on_pre_solve && !contact_filter;
    auto collect_member = [&](std::size_t i) {
        const Body &body = *bodies_[i];
        ccd_members_.push_back(i);
        centers.encapsulate(body.center_of_mass());
        // A moving prescribed body can inject energy without a finite mass bound.
        if (body.is_kinematic() || body.inverse_mass <= 0.0f) partition = false;
        energy2 += double(body.mass) * body.velocity.length_squared();
        if (body.angular_velocity != Vec3{}) {
            const Vec3 w = quat_inv_rotate(body.transform.rotation, body.angular_velocity);
            energy2 += w.dot(body.inertia * w);
        }
        if (body.material.restitution > 1.0f) partition = false;
        for (const auto &f : body.fixtures)
            if (f && f->material.restitution > 1.0f) partition = false;
    };
    if (nonstatic_slots_valid_) {
        ccd_static_count_ = n >= nonstatic_slots_.size() ? (n - nonstatic_slots_.size()) : 0;
        for (std::size_t i : nonstatic_slots_)
            collect_member(i);
        if (ccd_static_count_ > 0 && ccd_static_count_ <= ccd_static_proxies_.size()) {
            std::size_t found = 0;
            for (std::size_t i = 0; i < n && found < ccd_static_count_; ++i)
                if (bodies_[i]->is_static())
                    ccd_static_proxies_[found++].first = i;
        }
    } else {
        for (std::size_t i = 0; i < n; ++i) {
            const Body &body = *bodies_[i];
            if (body.is_static()) {
                if (ccd_static_count_ < ccd_static_proxies_.size())
                    ccd_static_proxies_[ccd_static_count_].first = i;
                ++ccd_static_count_;
                continue;
            }
            collect_member(i);
        }
    }
    if (config_.enable_broadphase) {
        if (ccd_static_count_ <= ccd_static_proxies_.size()) {
            for (std::size_t k = 0; k < ccd_static_count_; ++k) {
                auto &[slot, bounds] = ccd_static_proxies_[k];
                bounds = body_swept_aabb(slot, 0).expanded(std::max(broadphase_margin(), config_.ccd.tolerance));
            }
        } else {
            sync_broadphase(false);
        }
    }
    const Vec3 spread = centers.extents();
    int axis = spread.y > spread.x ? 1 : 0;
    if (spread.z > spread[axis]) axis = 2;
    if (partition) {
        // Passive impulses redistribute the initial kinetic energy. Bound the
        // whole reachable ball, including trajectories after a bounce or wake.
        for (std::size_t i : ccd_members_) {
            const Body &b = *bodies_[i];
            const Vec3 center = b.center_of_mass();
            const float reach = solid_radius(b) + b.local_center.length() + config_.ccd.tolerance +
                                float(std::sqrt(std::max(0.0, energy2) * b.inverse_mass)) * dt;
            ccd_reach_[i] = AABB{center, center}.expanded(reach);
        }
        std::sort(ccd_members_.begin(), ccd_members_.end(), [&](auto a, auto b) {
            const float x = ccd_reach_[a].min[axis], y = ccd_reach_[b].min[axis];
            return x == y ? a < b : x < y;
        });
    }
    ccd_workspace_.swept_bounds.resize(n);
    ccd_workspace_.is_mover.resize(n);
    ccd_workspace_.held.assign(n, 0);
    ccd_visit_stamp_.resize(n);
    bool hit = false;
    float longest_hold = 0.0f;
    for (std::size_t first = 0; first < ccd_members_.size();) {
        std::size_t end = ccd_members_.size();
        if (partition) {
            float hi = ccd_reach_[ccd_members_[first]].max[axis];
            for (end = first + 1; end < ccd_members_.size(); ++end) {
                const auto &next = ccd_reach_[ccd_members_[end]];
                if (next.min[axis] > hi) break;
                hi = std::max(hi, next.max[axis]);
            }
        }
        const auto members = std::span(ccd_members_).subspan(first, end - first);
        if (std::any_of(members.begin(), members.end(), [&](auto i) { return ccd_eligible(*bodies_[i]); })) {
            ++ccd_statistics_.swept_islands;
            hit |= advance_ccd_island(members, dt, longest_hold);
        } else {
            for (auto i : members) integrate_body_position(*bodies_[i], dt);
        }
        first = end;
    }
    ccd_statistics_.advanced_time = std::max(0.0f, ccd_statistics_.advanced_time - longest_hold);
    ccd_statistics_.remaining_time = std::max(ccd_statistics_.remaining_time, longest_hold);
    step_statistics_.ccd_ms += milliseconds(t0);
    return hit;
}

bool advance_ccd_island(std::span<const std::size_t> members, float dt, float &longest_hold) {
    float remaining = dt;
    const int max_sub = std::max(1, config_.ccd.max_substeps);
    auto &[movers, swept_bounds, is_mover, batch_hits, held] = ccd_workspace_;

    // After the impulse budget is spent, each further TOI holds its moving
    // endpoints at contact. Other trajectories are rechecked against those poses.
    int resolved_times = 0;
    bool window_limited = false;
    auto advance_unheld = [&](float interval) {
        for (auto i : members)
            if (!held[i]) integrate_body_position(*bodies_[i], interval);
    };
    auto point_velocity = [&](const Body &b, const Vec3 &arm) -> Vec3 {
        if (b.is_static() || b.sleeping || held[b.slot]) return {};
        return b.fixed_rotation ? b.velocity : b.velocity + b.angular_velocity.cross(arm);
    };
    while (remaining > 0.0f) {
        movers.clear();
        bool any_motion = false;
        AABB mover_centers = AABB::empty();
        for (auto i : members) {
            const Body &b = *bodies_[i];
            is_mover[i] = !held[i] && !b.sleeping &&
                          (b.velocity != Vec3{} || (!b.fixed_rotation && b.angular_velocity != Vec3{}));
            any_motion |= is_mover[i] != 0;
        }
        if (!any_motion) break;
        for (auto i : members) {
            const AABB sb = body_swept_aabb(i, is_mover[i] ? remaining : 0.0f);
            if (!valid(sb)) continue;
            swept_bounds[i] = sb;
            movers.push_back(i);
            mover_centers.encapsulate(sb.center());
        }
        if (movers.empty()) {
            advance_unheld(remaining);
            break;
        }
        constexpr float kSimultaneousTol = 1.0e-5f;
        float earliest = 1.0f;
        batch_hits.clear();

        auto make_sweep = [&](const Body &b, const Shape &shape, Transform local) {
            // The integrator translates the mass centre and rotates the shape about it.
            const bool moving = !b.is_static() && is_mover[b.slot];
            const Vec3 travel = moving && !b.fixed_rotation && b.angular_velocity.length_squared() > 1.0e-14f
                                  ? b.angular_velocity * remaining : Vec3{};
            const Transform start{b.center_of_mass(), b.transform.rotation};
            const Transform end{moving ? start.position + b.velocity * remaining : start.position, start.rotation};
            local.position -= b.local_center;
            return ShapeSweep{&shape, start, end, bounding_radius(shape) + local.position.length(), local, travel};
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

            auto test_fixtures = [&](const Shape &sa, const Transform &fa_local,
                                     std::uint32_t ga, std::uint32_t ma, const Fixture *fa_ptr,
                                     const Shape &sb, const Transform &fb_local,
                                     std::uint32_t gb, std::uint32_t mb, const Fixture *fb_ptr) {
                if ((ma & gb) == 0 || (mb & ga) == 0) return;
                if (contact_filter && fa_ptr && fb_ptr && !contact_filter(*fa_ptr, *fb_ptr)) return;
                const ShapeSweep sweep_a = make_sweep(ba, sa, fa_local);
                const ShapeSweep sweep_b = make_sweep(bb, sb, fb_local);
                // Let the discrete solver settle slow persistent contacts. Keep exact
                // sweeps for bullets and motion comparable to the moving shape's width.
                if (!ba.bullet && !bb.bullet && config_.ccd.linear_slop > 0) {
                    const float motion = ((sweep_a.end.position - sweep_a.start.position) -
                                          (sweep_b.end.position - sweep_b.start.position)).length() +
                                         sweep_a.angle() * sweep_a.angular_radius + sweep_b.angle() * sweep_b.angular_radius;
                    auto thickness = [](const Shape &s) {
                        const Vec3 size = compute_aabb(s, Transform::identity()).extents();
                        return 0.25f * std::min({size.x, size.y, size.z});
                    };
                    if ((ba.is_static() || motion < thickness(sa)) &&
                        (bb.is_static() || motion < thickness(sb))) {
                        if (motion <= config_.ccd.linear_slop) return;
                        // A small non-bullet displacement can terminate within a
                        // support face after a fall. Its full manifold at the end
                        // is better conditioned than repeated single-point TOIs.
                        // Keep continuous detection if the endpoint misses it.
                        const auto *box_a = std::get_if<Box>(&sa), *box_b = std::get_if<Box>(&sb);
                        const auto &material_a = fa_ptr ? fa_ptr->material : ba.material;
                        const auto &material_b = fb_ptr ? fb_ptr->material : bb.material;
                        if (box_a && box_b && !on_pre_solve && material_a.restitution == 0 &&
                            material_b.restitution == 0 && motion < std::min(thickness(sa), thickness(sb))) {
                            const auto endpoint = detail::collide_box_box(*box_a, sweep_a.evaluate(1.0f),
                                                                          *box_b, sweep_b.evaluate(1.0f));
                            if (endpoint.count > 1) return;
                        }
                    }
                }
                ++ccd_statistics_.sweeps;
                const SweepHit sh = sweep_shapes(sweep_a, sweep_b, config_.ccd);
                if (sh.nonconvergent) ++ccd_statistics_.nonconvergent;
                const bool unresolved = sh.nonconvergent && (!sh.hit || sh.safe_fraction < sh.fraction);
                const float fraction = unresolved ? sh.safe_fraction : sh.fraction;
                if ((!sh.hit && !unresolved) || fraction > earliest + kSimultaneousTol)
                    return;

                if (!unresolved && fraction == 0.0f) {
                    // Angular bounds used by conservative advancement can be
                    // positive even while these two contact points separate.
                    const Vec3 relative = point_velocity(ba, sh.point - ba.center_of_mass()) -
                                          point_velocity(bb, sh.point - bb.center_of_mass());
                    if (relative.dot(sh.normal) <= 0.0f) {
                        ++ccd_statistics_.zero_time_repeats;
                        ccd_statistics_.record(CcdFailure::ZeroTimeRepeat, ia, ib, dt - remaining, remaining);
                        return;
                    }
                }

                const Material &mat_a = fa_ptr ? fa_ptr->material : ba.material;
                const Material &mat_b = fb_ptr ? fb_ptr->material : bb.material;
                float pair_friction = std::sqrt(std::max(0.0f, mat_a.friction * mat_b.friction));
                float pair_restitution = std::max(mat_a.restitution, mat_b.restitution);
                if (!unresolved && on_pre_solve) {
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
                if (fraction + kSimultaneousTol < earliest) {
                    earliest = fraction;
                    batch_hits.clear();
                } else {
                    earliest = std::min(earliest, fraction);
                }
                batch_hits.push_back({ia, ib, sh.normal, sh.point, pair_friction, pair_restitution, unresolved});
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
                if (!is_mover[ia] && !is_mover[ib]) continue;
                if (swept_bounds[ia].overlaps(swept_bounds[ib]))
                    test_pair(std::min(ia, ib), std::max(ia, ib));
                else
                    ++ccd_statistics_.fast_rejections;
            }
        }

        // A static body can have several proxies. Sweep each body's fixtures once per mover.
        for (std::size_t ia : movers) {
            if (!is_mover[ia]) continue;
            if (config_.enable_broadphase && ccd_static_count_ <= ccd_static_proxies_.size()) {
                for (std::size_t k = 0; k < ccd_static_count_; ++k) {
                    const auto &[ib, bounds] = ccd_static_proxies_[k];
                    if (swept_bounds[ia].overlaps(bounds)) test_pair(ia, ib);
                }
            } else if (config_.enable_broadphase) {
                if (++ccd_query_serial_ == 0) {
                    std::fill(ccd_visit_stamp_.begin(), ccd_visit_stamp_.end(), 0);
                    ++ccd_query_serial_;
                }
                tree_.query(swept_bounds[ia], [&](std::uint32_t pid) {
                    const std::size_t ib = proxies_[pid].body;
                    if (!bodies_[ib]->is_static() || ccd_visit_stamp_[ib] == ccd_query_serial_) return;
                    ccd_visit_stamp_[ib] = ccd_query_serial_;
                    test_pair(ia, ib);
                });
            } else {
                for (std::size_t ib = 0; ib < bodies_.size(); ++ib)
                    if (bodies_[ib]->is_static()) test_pair(ia, ib);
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
                longest_hold = std::max(longest_hold, remaining);
                ++ccd_statistics_.budget_exhausted;
                const auto &first = batch_hits.front();
                ccd_statistics_.record(CcdFailure::ImpactBudget, first.i, first.j, dt - remaining, remaining);
                ccd_statistics_.limited = true;
                window_limited = true;
            }
            for (const PendingCcdHit &hit : batch_hits) {
                if (is_mover[hit.i]) held[hit.i] = 1;
                if (is_mover[hit.j]) held[hit.j] = 1;
            }
            continue;
        }

        bool resolved = false;
        // Resolve ALL simultaneous hits at this TOI timestamp in one batch.
        for (const auto &h : batch_hits) {
            if (h.unresolved) {
                ccd_statistics_.record(CcdFailure::NonConvergence, h.i, h.j, dt - remaining, remaining);
                longest_hold = std::max(longest_hold, remaining);
                ccd_statistics_.limited = true;
                if (is_mover[h.i]) held[h.i] = 1;
                if (is_mover[h.j]) held[h.j] = 1;
                continue;
            }
            resolved = true;
            Body &ba = *bodies_[h.i];
            Body &bb = *bodies_[h.j];
            const bool a_dyn = !held[h.i] && (ba.type == BodyType::Dynamic && ba.inverse_mass > 0.0f);
            const bool b_dyn = !held[h.j] && (bb.type == BodyType::Dynamic && bb.inverse_mass > 0.0f);
            if (a_dyn && ba.sleeping) ba.wake();
            if (b_dyn && bb.sleeping) bb.wake();

            const Vec3 ra = h.point - ba.center_of_mass();
            const Vec3 rb = h.point - bb.center_of_mass();
            const Vec3 va = point_velocity(ba, ra);
            const Vec3 vb = point_velocity(bb, rb);
            const Vec3 rel_v = va - vb; // h.normal points from A to B; >0 is approaching.
            const float vn = rel_v.dot(h.normal);
            if (vn <= 0.0f)
                continue;

            const Mat3 inv_ia = a_dyn ? cached_inverse_inertia(ba) : Mat3::zero();
            const Mat3 inv_ib = b_dyn ? cached_inverse_inertia(bb) : Mat3::zero();
            const float ima = a_dyn ? ba.inverse_mass : 0.0f;
            const float imb = b_dyn ? bb.inverse_mass : 0.0f;
            const Vec3 ra_n = ra.cross(h.normal);
            const Vec3 rb_n = rb.cross(h.normal);
            const float kn = ba.directional_mass(h.normal, ima) + bb.directional_mass(h.normal, imb)
                           + ra_n.dot(inv_ia * ra_n) + rb_n.dot(inv_ib * rb_n);
            if (kn <= 1.0e-12f)
                continue;

            const float jn = (1.0f + h.restitution) * vn / kn;
            const Vec3 pn = h.normal * jn;
            if (a_dyn) {
                ba.velocity -= ba.project_linear(pn) * ima;
                ba.angular_velocity -= inv_ia * ra.cross(pn);
            }
            if (b_dyn) {
                bb.velocity += bb.project_linear(pn) * imb;
                bb.angular_velocity += inv_ib * rb.cross(pn);
            }
            if (h.friction > 0.0f) {
                const Vec3 rv_after = point_velocity(ba, ra) - point_velocity(bb, rb);
                Vec3 tang = rv_after - h.normal * rv_after.dot(h.normal);
                const float t_len = tang.length();
                if (t_len > 1.0e-6f) {
                    tang /= t_len;
                    const Vec3 ra_t = ra.cross(tang);
                    const Vec3 rb_t = rb.cross(tang);
                    const float kt = ba.directional_mass(tang, ima) + bb.directional_mass(tang, imb)
                                   + ra_t.dot(inv_ia * ra_t) + rb_t.dot(inv_ib * rb_t);
                    if (kt > 1.0e-12f) {
                        const float jt = std::clamp(t_len / kt, 0.0f, h.friction * jn);
                        const Vec3 pt = tang * jt;
                        if (a_dyn) {
                            ba.velocity -= ba.project_linear(pt) * ima;
                            ba.angular_velocity -= inv_ia * ra.cross(pt);
                        }
                        if (b_dyn) {
                            bb.velocity += bb.project_linear(pt) * imb;
                            bb.angular_velocity += inv_ib * rb.cross(pt);
                        }
                    }
                }
            }
            ++ccd_statistics_.toi_hits;
        }

        if (resolved) {
            ++resolved_times;
            ++ccd_statistics_.substeps;
        }
    }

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
        if (advance_positions_with_ccd(dt)) {
            ++step_statistics_.toi_refresh_windows;
            build_contacts(dt, last_window);
        }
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
        if (s > 0)
            refresh_contacts(active_constraints_, h);
        solve_velocities(h, vel_iters, true, true);
        advance_positions_with_ccd(h);
        if (config_.contact_hertz > 0.0f) {
            solve_velocities(h, relax_iters, false, false);
        } else {
            solve_positions(pos_iters);
        }
    }
}

struct SleepGroup {
    std::size_t count{};
    int min_counter{std::numeric_limits<int>::max()};
    bool any_awake{}, all_quiet{true};
};
std::vector<SleepGroup> sleep_groups_workspace_;

void update_sleep() {
    const std::size_t n = bodies_.size();
    if (n == 0) {
        all_sleeping_ = true;
        return;
    }

    constexpr float kLinSleepSq = 0.05f * 0.05f;
    constexpr float kAngSleepSq = 0.05f * 0.05f;
    constexpr int kSleepFrames = 30;

    const bool use_sparse = nonstatic_slots_valid_ && nonstatic_slots_.size() * 2 < n;
    auto &parent = union_parents_;
    if (parent.size() < n) parent.resize(n);
    if (use_sparse) {
        for (std::size_t i : nonstatic_slots_)
            parent[i] = static_cast<std::uint32_t>(i);
    } else {
        for (std::size_t i = 0; i < n; ++i)
            parent[i] = static_cast<std::uint32_t>(i);
    }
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

    auto &groups = sleep_groups_workspace_;
    if (use_sparse) {
        if (groups.size() < n) groups.resize(n);
        for (std::size_t i : nonstatic_slots_) groups[i] = {};
    } else {
        groups.assign(n, {});
    }
    auto visit_dynamic = [&](auto &&fn) {
        if (use_sparse) {
            for (std::size_t i : nonstatic_slots_)
                if (bodies_[i]->type == BodyType::Dynamic) fn(i);
        } else {
            for (std::size_t i = 0; i < n; ++i)
                if (bodies_[i]->type == BodyType::Dynamic) fn(i);
        }
    };
    visit_dynamic([&](std::size_t i) {
        Body &b = *bodies_[i];
        const auto root = find_root(static_cast<std::uint32_t>(i));
        parent[i] = root;
        auto &g = groups[root];
        ++g.count;
        g.any_awake |= !b.sleeping;
        const bool quiet = b.velocity.length_squared() <= kLinSleepSq &&
                           b.angular_velocity.length_squared() <= kAngSleepSq &&
                           b.force.length_squared() == 0.0f && b.torque.length_squared() == 0.0f;
        if (!quiet) {
            g.all_quiet = false;
            b.sleep_counter = 0;
        } else {
            if (!b.sleeping) ++b.sleep_counter;
            g.min_counter = std::min(g.min_counter, b.sleep_counter);
        }
    });

    std::size_t awake_count = 0, sleep_groups = 0, moving_groups = 0;
    if (use_sparse) {
        for (std::size_t i : nonstatic_slots_) {
            const auto &g = groups[i];
            if (!g.count) continue;
            if (!g.all_quiet) { ++moving_groups; awake_count += g.count; }
            else if (!g.any_awake || g.min_counter >= kSleepFrames) ++sleep_groups;
            else { ++step_statistics_.settling_groups; awake_count += g.count; }
        }
    } else {
        for (const auto &g : groups) {
            if (!g.count) continue;
            if (!g.all_quiet) { ++moving_groups; awake_count += g.count; }
            else if (!g.any_awake || g.min_counter >= kSleepFrames) ++sleep_groups;
            else { ++step_statistics_.settling_groups; awake_count += g.count; }
        }
    }
    visit_dynamic([&](std::size_t i) {
        Body &b = *bodies_[i];
        const auto &g = groups[parent[i]];
        if (!g.all_quiet) {
            b.sleeping = false;
            b.sleep_counter = 0;
        } else if (g.any_awake && g.min_counter >= kSleepFrames) {
            b.sleeping = true;
            b.velocity = {};
            b.angular_velocity = {};
        }
    });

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
