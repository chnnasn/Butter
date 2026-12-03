#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    // One integration/solve window of `step()`.
    //
    // Forces remain constant over the frame and are integrated using each
    // window's dt. Clear the accumulators only after the final integration.
    // `last` marks the window that publishes contact and trigger transitions,
    // which are still reported once per frame.
    //
    // Everything else -- detection, warm starting, the velocity solve, the
    // position integration, re-detection and the position solve -- runs once
    // per window. That is the whole point of sub-stepping: a stack corrected by
    // one large position pass against a pose the solver has already
    // over-corrected is instead corrected by `substeps` small passes, each one
    // taken from a pose the previous window left in equilibrium.
    void advance(float dt, bool first, bool last) {
        bool has_event_bodies = false;
        for (auto &p : bodies_) {
            has_event_bodies |= !p->use_default_shape || p->trigger;
            if (first) {
                if (p->sleeping && p->type == BodyType::Dynamic &&
                    (p->force.length_squared() > 0 || p->torque != 0 ||
                     p->velocity.length_squared() > 0 || p->angular_velocity != 0))
                    p->wake();
            }
            if (p->is_dynamic()) {
                p->velocity += (config_.gravity + p->force * p->inverse_mass) * dt;
                p->angular_velocity += p->torque * p->inverse_inertia * dt;
            }
            if (last) {
                p->force = {};
                p->torque = 0;
            }
            if (p->is_dynamic()) {
                p->velocity *= std::max(0.0f, 1.0f - p->linear_damping * dt);
                p->angular_velocity *= std::max(0.0f, 1.0f - p->angular_damping * dt);
            }
            if (p->fixed_rotation)
                p->angular_velocity = 0;
        }
        // Resting contacts absorb gravity before CCD sees them as new impacts.
        // Joints warm start alongside them: applying the previous window's
        // accumulated impulse up front is what turns a hinge chain from soft to
        // rigid.
        for (auto &joint : joints_)
            joint->warm_start();
        build_constraints(dt, true);
        build_solver_islands();
        solve_velocities(dt);
        // Joint velocities are solved *before* positions are integrated, so the
        // integration never uses a velocity the joint already rejects. Doing it
        // afterwards (the old order) made the position pass do the velocity
        // pass's job and pumped energy into every swing.
        //
        // With `interleave_joints` they were already solved, inside the island
        // sweep above.
        if (!config_.interleave_joints)
            solve_joint_velocities(dt);
        // The first detection still validates public edits and filtering every
        // step. With no awake dynamics or moving kinematics, no geometry can
        // change during integration: retain its constraints and event candidates.
        bool stationary = std::all_of(bodies_.begin(), bodies_.end(), [](const auto &b) {
            return (b->type != BodyType::Dynamic || b->sleeping) &&
                   (b->type != BodyType::Kinematic ||
                    (b->velocity.length_squared() == 0 && b->angular_velocity == 0));
        });
        // `step_continuous` publishes its own counters, so a frame with several
        // windows needs to fold them together rather than let the last window
        // overwrite the rest. With one window this is an identity.
        if (first)
            ccd_frame_totals_ = {};
        if (stationary) {
            CcdStatistics idle;
            idle.advanced_time = dt;
            ccd_frame_totals_.accumulate(idle);
            ccd_statistics_ = ccd_frame_totals_;
            ++step_statistics_.stationary_steps;
        } else {
            auto ccd_start = Clock::now();
            step_continuous(dt);
            step_statistics_.ccd_ms += milliseconds(ccd_start);
            ccd_frame_totals_.accumulate(ccd_statistics_);
            ccd_statistics_ = ccd_frame_totals_;
            // Integration moved bodies, so the broad-phase snapshot scan has to
            // run again before anyone may claim the contacts are unchanged.
            ++motion_epoch_;
            build_constraints(dt, false);
            build_solver_islands();
            solve_velocities(dt, false, true);
        }
        // Transitions are a frame-level report: they are published once, from
        // the pose the frame ended in. With a single window this is the same
        // place as before.
        if (last) {
        auto event_start = Clock::now();
        if (contact_build_ran_ &&
            (has_event_bodies || !active_contacts_.empty() || !active_triggers_.empty())) {
        current_triggers_.clear();
        current_contacts_.clear();
        for_each_candidate_pair([&](std::size_t i, std::size_t j) {
            Body &a = *bodies_[i];
            Body &b = *bodies_[j];
            visit_pairs(a, b, [&](Fixture &fa, Fixture &fb) {
                if (a.use_default_shape && b.use_default_shape && !fa.trigger && !fb.trigger)
                    return; // Legacy solid bodies have no fixture contact events.
                Contact c;
                if (!allowed(fa, fb))
                    return;
                // Velocity solving has not changed geometry since detection.
                // Solid event membership uses that same result; triggers still
                // need their own overlap test because they create no constraints.
                bool touching =
                    !fa.trigger && !fb.trigger
                        ? std::binary_search(solid_contacts_.begin(), solid_contacts_.end(),
                                             contact_key(fa, fb))
                        : test(fa.shape, fixture_transform(fa), fb.shape, fixture_transform(fb), c);
                if (!touching)
                    return;
                if (!contact_cache_.contains(contact_key(fa, fb))) {
                    if (fa.body->type == BodyType::Dynamic && fa.body->sleeping)
                        fa.body->wake();
                    if (fb.body->type == BodyType::Dynamic && fb.body->sleeping)
                        fb.body->wake();
                }
                if (a.use_default_shape && b.use_default_shape) {
                    if (fa.trigger || fb.trigger)
                        current_triggers_.push_back(pair_key(i, j));
                } else if (!a.use_default_shape && !b.use_default_shape) {
                    auto key = std::make_pair(&fa, &fb);
                    current_contacts_.push_back(key);
                    if (insert_active_contact(key) && on_contact)
                        on_contact(fa, fb, true);
                }
            });
        });
        std::sort(current_contacts_.begin(), current_contacts_.end());
        current_contacts_.erase(std::unique(current_contacts_.begin(), current_contacts_.end()),
                                current_contacts_.end());
        if (!active_contacts_.empty()) {
            std::size_t write = 0;
            for (std::size_t r = 0; r < active_contacts_.size(); ++r) {
                const auto key = active_contacts_[r];
                if (!std::binary_search(current_contacts_.begin(), current_contacts_.end(), key)) {
                    if (on_contact)
                        on_contact(*key.first, *key.second, false);
                } else {
                    active_contacts_[write++] = key;
                }
            }
            active_contacts_.resize(write);
        }
        std::sort(current_triggers_.begin(), current_triggers_.end());
        current_triggers_.erase(std::unique(current_triggers_.begin(), current_triggers_.end()),
                                current_triggers_.end());
        for (auto key : current_triggers_)
            if (insert_active_trigger(key) && on_trigger) {
                auto [i, j] = unpack_key(key);
                emit_trigger(*bodies_[i], *bodies_[j], true);
            }
        if (!active_triggers_.empty()) {
            std::size_t write = 0;
            for (std::size_t r = 0; r < active_triggers_.size(); ++r) {
                const auto key = active_triggers_[r];
                if (!std::binary_search(current_triggers_.begin(), current_triggers_.end(), key)) {
                    auto [i, j] = unpack_key(key);
                    if (on_trigger)
                        emit_trigger(*bodies_[i], *bodies_[j], false);
                } else {
                    active_triggers_[write++] = key;
                }
            }
            active_triggers_.resize(write);
        }
        step_statistics_.detection_ms += milliseconds(event_start);
        step_statistics_.events_ms += milliseconds(event_start);
        } // contacts unchanged: event state, triggers and callbacks are unchanged too
        } // not the last window: publish no transitions yet
        // Kinematics have been integrated by now, so this is the pose the
        // position solver will see. Static obstacles are re-filed once and then
        // never touched again.
        auto obstacle_start = Clock::now();
        sync_obstacles();
        step_statistics_.cache_ms += milliseconds(obstacle_start);
        auto position_start = Clock::now();
        const int pos_iterations =
            config_.position_iterations > 0 ? config_.position_iterations : config_.solver_iterations;
        for (int iteration = 0; iteration < pos_iterations; ++iteration) {
            for (const SolverIsland &island : solver_islands_) {
                // Springs fold their whole response into solve(), so they only
                // need the velocity pass; everything else projects its position
                // error here, after the integration has already happened.
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    auto &joint = *joints_[island_joints_[k]];
                    if (joint.spring_stiffness > 0)
                        continue;
                    auto ta = joint.a->transform, tb = joint.b->transform;
                    joint.solve_position(dt);
                    guard_projection(*joint.a, ta, body_projection_radius(joint.a->slot));
                    guard_projection(*joint.b, tb, body_projection_radius(joint.b->slot));
                    if (!config_.track_direct_field_writes) {
                        if (joint.a->is_dynamic())
                            engine_mutations_.mark(joint.a->slot);
                        if (joint.b->is_dynamic())
                            engine_mutations_.mark(joint.b->slot);
                    }
                }
                if (config_.contact_hertz <= 0)
                    for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                        solve_position(constraints_[island_constraints_[k]]);
            }
        }
        step_statistics_.position_ms += milliseconds(position_start);
    }
    // Box2D-v3-style lightweight sub-stepping: broadphase, contact detection,
    // island construction and obstacle syncing run once per frame while each
    // substep performs force integration, velocity solve, position advance and
    // either soft unbiased velocity relaxation (`contact_hertz > 0`) or a
    // compact local-anchor position pass. Bullets and fast bodies still invoke
    // `step_continuous` so thin-wall CCD protection is preserved.
    void advance_lightweight(float dt, int substeps) {
        const float window = dt / float(substeps);
        lightweight_frame_ = true;
        lightweight_moved_.clear();
        if (++lightweight_moved_epoch_ == 0) {
            std::fill(lightweight_moved_stamp_.begin(), lightweight_moved_stamp_.end(), 0);
            ++lightweight_moved_epoch_;
        }
        // Stale stamps hold older epochs, and 0 never collides because the
        // epoch starts at 1 and skips 0 on wrap; the array only has to grow
        // with the world. Zeroing it unconditionally would make the epoch
        // scheme pointless and add an O(bodies) walk per frame.
        if (lightweight_moved_stamp_.size() != bodies_.size())
            lightweight_moved_stamp_.assign(bodies_.size(), 0);
        bool has_event_bodies = false;
        bool need_ccd_substep = false;
        for (auto &p : bodies_) {
            has_event_bodies |= !p->use_default_shape || p->trigger;
            if (p->sleeping && p->type == BodyType::Dynamic &&
                (p->force.length_squared() > 0 || p->torque != 0 ||
                 p->velocity.length_squared() > 0 || p->angular_velocity != 0))
                p->wake();
            if (p->bullet)
                need_ccd_substep = true;
        }
        // Build contacts, islands and obstacle index once for the frame.
        build_constraints(window, true);
        build_solver_islands();
        auto obstacle_start = Clock::now();
        sync_obstacles();
        step_statistics_.cache_ms += milliseconds(obstacle_start);
        ccd_frame_totals_ = {};
        const int pos_iterations =
            config_.position_iterations > 0
                ? config_.position_iterations
                : config_.solver_iterations;
        for (int s = 0; s < substeps; ++s) {
            const bool last = (s + 1 == substeps);
            bool any_moving = false;
            bool fast_mover = need_ccd_substep;
            for (auto &p : bodies_) {
                if (p->is_dynamic()) {
                    p->velocity += (config_.gravity + p->force * p->inverse_mass) * window;
                    p->angular_velocity += p->torque * p->inverse_inertia * window;
                    p->velocity *= std::max(0.0f, 1.0f - p->linear_damping * window);
                    p->angular_velocity *= std::max(0.0f, 1.0f - p->angular_damping * window);
                    if (p->fixed_rotation)
                        p->angular_velocity = 0;
                    const float speed_sq = p->velocity.length_squared();
                    if (speed_sq > 0 || p->angular_velocity != 0) {
                        any_moving = true;
                        // The swept extent of the fastest point on the body
                        // this window: linear travel plus the arc the outline
                        // sweeps about the centroid. A thin rod spinning
                        // near a stationary centre barely moves its origin,
                        // and a linear-only test let its tips sweep
                        // straight through a wall the discrete phase had not
                        // seen yet. The radius comes from the filed body
                        // bounds, which the substeps keep current.
                        float travel = std::sqrt(speed_sq) * window;
                        if (p->angular_velocity != 0) {
                            const float radius = body_projection_radius(p->slot);
                            if (radius > 0)
                                travel += std::abs(p->angular_velocity) * radius * window;
                        }
                        // 0.2 m per window, the threshold the linear-only
                        // form of this test used.
                        if (travel > 0.2f)
                            fast_mover = true;
                    }
                } else if (p->type == BodyType::Kinematic &&
                           (p->velocity.length_squared() > 0 || p->angular_velocity != 0)) {
                    any_moving = true;
                    // A fast-spinning kinematic platform sweeps the dynamics
                    // resting on it just as hard as a fast dynamic does.
                    float travel = p->velocity.length() * window;
                    if (p->angular_velocity != 0) {
                        const float radius = body_projection_radius(p->slot);
                        if (radius > 0)
                            travel += std::abs(p->angular_velocity) * radius * window;
                    }
                    if (travel > 0.2f)
                        fast_mover = true;
                }
                if (last) {
                    p->force = {};
                    p->torque = 0;
                }
            }
            // Substep 0 already had contact warm-start applied by
            // `build_constraints(window, true)`; subsequent substeps re-apply
            // the single-substep converged impulses so `hot` stays at 1*window
            // rather than accumulating `substeps * window`.
            for (auto &joint : joints_)
                joint->warm_start();
            if (s > 0)
                apply_warm_start();
            solve_velocities(window, true);
            if (!config_.interleave_joints)
                solve_joint_velocities(window);
            if (!any_moving) {
                CcdStatistics idle;
                idle.advanced_time = window;
                ccd_frame_totals_.accumulate(idle);
                ++step_statistics_.stationary_steps;
            } else if (config_.ccd.enabled && fast_mover) {
                auto ccd_start = Clock::now();
                step_continuous(window);
                step_statistics_.ccd_ms += milliseconds(ccd_start);
                ccd_frame_totals_.accumulate(ccd_statistics_);
                // The continuous pass may have carried any mover part of the
                // way and clamped the rest; the refresh below cannot know which
                // ones, so this rare branch marks every possible mover.
                for (auto &p : bodies_)
                    if (p->type != BodyType::Static)
                        mark_lightweight_moved(p->slot);
            } else {
                for (auto &p : bodies_) {
                    if (p->is_dynamic() || p->type == BodyType::Kinematic) {
                        if (p->velocity.x == 0 && p->velocity.y == 0 && p->angular_velocity == 0)
                            continue;
                        p->transform.position += p->velocity * window;
                        if (p->angular_velocity != 0)
                            p->rotate_by(p->angular_velocity * window);
                        mark_lightweight_moved(p->slot);
                        if (!config_.track_direct_field_writes)
                            engine_mutations_.mark(p->slot);
                    }
                }
                CcdStatistics disc;
                disc.advanced_time = window;
                ccd_frame_totals_.accumulate(disc);
            }
            // The manifolds detected at the frame start are now behind the
            // substep's integration: their anchors are local and stay valid,
            // but the world normal, the manifold points and the restitution
            // targets drift as the bodies settle, and a stack solved against
            // day-old geometry both creeps and walks sideways. Re-detect the
            // candidate pairs of everything this frame has moved -- the list
            // is collected by the engine's own integration and position
            // passes, so this costs no broad-phase scan per substep. The
            // refresh rewrites constraints in place and declines when the
            // contact *set* must change; that fallback is what the next
            // frame's build answers.
            // Keep the broad phase current for this frame's own movers, per
            // substep. Two things ride on it:
            //
            // * A pair that comes into speculative range mid-frame has to be
            //   discovered while it is still speculative; the frame-start
            //   build only sees the pair set as of the previous refresh.
            // * The next frame's build has to recognise the frame's own
            //   motion as ordinary engine writes. A body left filed at the
            //   frame-start pose reads as externally edited, forces a full
            //   rebuild, and a rebuild re-matches warm-start impulses by
            //   feature id and proximity: every mismatch resets an
            //   accumulator, and a 50x crate on light boxes creeps and walks
            //   sideways on exactly those resets. Refiling lets the build
            //   take its retain path instead, which carries the accumulated
            //   impulses across untouched.
            //
            // This is the scan-free half of what `sync_broadphase` does for
            // the classic window: the movers are known, so there is no
            // O(bodies) snapshot comparison to run. The two passes mirror
            // `sync_broadphase` exactly: every mover is re-filed first (a
            // pair derived from another mover's stale box would see a gap
            // that no longer exists), a mover whose tree leaf was re-inserted
            // also refreshes its fat-box adjacency -- `refresh_pairs` walks
            // only that superset, so an approach missed here is invisible to
            // it -- and only then are the movers' candidate pairs re-derived.
            // The re-file has already snapshotted the new pose, so the next
            // frame's registry scan will report the movers as unmoved; any
            // pair membership the re-derivation changed therefore rides in
            // `pairs_changed_offline_`, which is what makes the frame-start
            // build rebuild instead of retaining a frozen contact set.
            {
                const float margin = fat_margin();
                for (std::size_t index : lightweight_moved_) {
                    if (index >= bodies_.size())
                        continue;
                    if (refresh_body_proxies(index, margin) && config_.enable_broadphase)
                        refresh_fat_neighbors(index);
                }
                for (std::size_t index : lightweight_moved_) {
                    if (index >= bodies_.size())
                        continue;
                    if (refresh_pairs(index, margin))
                        pairs_changed_offline_ = true;
                }
            }
            // Offer the moved pairs an in-place manifold refresh so the
            // retained constraints' normals and points follow the substep's
            // geometry. The accumulators the sweeps have built must survive
            // the rewrite, so the cache is brought up to date first -- the
            // rewrite transfers impulses through it. Only a frame that
            // rebuilt its contacts has a stale cache; a retained frame
            // already holds the live accumulators in `points_` and its cache
            // is not consulted. The feasibility probe runs before the save:
            // a fully active scene fails the majority guard every substep,
            // and paying the transfer there every substep was pure overhead.
            if (contact_build_ran_ && collect_affected_pairs(lightweight_moved_, window)) {
                save_constraints(window);
                if (!refresh_pairs_in_place(lightweight_moved_, window, false) &&
                    refresh_conflict_) {
                    // The refresh aborted after mutating: a fixture pair that
                    // owned no constraint started touching (or the reverse),
                    // and the appended constraints leave the array unsorted
                    // and outside the islands. Retaining that state -- or
                    // worse, growing it every substep -- is the bug; rebuild
                    // now, from the candidate pairs the loops above keep
                    // current. The islands index into the constraint array,
                    // so they have to be rebuilt with it.
                    build_constraints(window, false, true);
                    build_solver_islands();
                }
            }
            if (config_.contact_hertz > 0) {
                solve_velocities(window, false);
                if (!config_.interleave_joints)
                    solve_joint_velocities(window);
            } else {
                auto position_start = Clock::now();
                for (int iteration = 0; iteration < pos_iterations; ++iteration) {
                    for (const SolverIsland &island : solver_islands_) {
                        for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                            auto &joint = *joints_[island_joints_[k]];
                            if (joint.spring_stiffness > 0)
                                continue;
                            auto ta = joint.a->transform, tb = joint.b->transform;
                            joint.solve_position(window);
                            guard_projection(*joint.a, ta, body_projection_radius(joint.a->slot));
                            guard_projection(*joint.b, tb, body_projection_radius(joint.b->slot));
                            if (joint.a->transform.position != ta.position ||
                                joint.a->transform.angle != ta.angle)
                                mark_lightweight_moved(joint.a->slot);
                            if (joint.b->transform.position != tb.position ||
                                joint.b->transform.angle != tb.angle)
                                mark_lightweight_moved(joint.b->slot);
                            if (!config_.track_direct_field_writes) {
                                if (joint.a->is_dynamic())
                                    engine_mutations_.mark(joint.a->slot);
                                if (joint.b->is_dynamic())
                                    engine_mutations_.mark(joint.b->slot);
                            }
                        }
                        for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                            solve_position(constraints_[island_constraints_[k]], fast_mover);
                    }
                }
                step_statistics_.position_ms += milliseconds(position_start);
            }
        }
        ccd_statistics_ = ccd_frame_totals_;
        ++motion_epoch_;
        contact_build_ran_ = true;
        if (has_event_bodies || !active_contacts_.empty() || !active_triggers_.empty()) {
            auto event_start = Clock::now();
            current_triggers_.clear();
            current_contacts_.clear();
            for_each_candidate_pair([&](std::size_t i, std::size_t j) {
                Body &a = *bodies_[i];
                Body &b = *bodies_[j];
                visit_pairs(a, b, [&](Fixture &fa, Fixture &fb) {
                    if (a.use_default_shape && b.use_default_shape && !fa.trigger && !fb.trigger)
                        return;
                    Contact c;
                    if (!allowed(fa, fb))
                        return;
                    if (!test(fa.shape, fixture_transform(fa), fb.shape, fixture_transform(fb), c))
                        return;
                    if (a.use_default_shape && b.use_default_shape) {
                        if (fa.trigger || fb.trigger)
                            current_triggers_.push_back(pair_key(i, j));
                    } else if (!a.use_default_shape && !b.use_default_shape) {
                        auto key = std::make_pair(&fa, &fb);
                        current_contacts_.push_back(key);
                        if (insert_active_contact(key) && on_contact)
                            on_contact(fa, fb, true);
                    }
                });
            });
            std::sort(current_contacts_.begin(), current_contacts_.end());
            current_contacts_.erase(std::unique(current_contacts_.begin(), current_contacts_.end()),
                                    current_contacts_.end());
            if (!active_contacts_.empty()) {
                std::size_t write = 0;
                for (std::size_t r = 0; r < active_contacts_.size(); ++r) {
                    const auto key = active_contacts_[r];
                    if (!std::binary_search(current_contacts_.begin(), current_contacts_.end(), key)) {
                        if (on_contact)
                            on_contact(*key.first, *key.second, false);
                    } else
                        active_contacts_[write++] = key;
                }
                active_contacts_.resize(write);
            }
            std::sort(current_triggers_.begin(), current_triggers_.end());
            current_triggers_.erase(std::unique(current_triggers_.begin(), current_triggers_.end()),
                                    current_triggers_.end());
            for (auto key : current_triggers_)
                if (insert_active_trigger(key) && on_trigger) {
                    auto [i, j] = unpack_key(key);
                    emit_trigger(*bodies_[i], *bodies_[j], true);
                }
            if (!active_triggers_.empty()) {
                std::size_t write = 0;
                for (std::size_t r = 0; r < active_triggers_.size(); ++r) {
                    const auto key = active_triggers_[r];
                    if (!std::binary_search(current_triggers_.begin(), current_triggers_.end(), key)) {
                        auto [i, j] = unpack_key(key);
                        if (on_trigger)
                            emit_trigger(*bodies_[i], *bodies_[j], false);
                    } else
                        active_triggers_[write++] = key;
                }
                active_triggers_.resize(write);
            }
            step_statistics_.events_ms += milliseconds(event_start);
        }
        // The flag told `solve_position` to report its corrections into this
        // frame's moved list; a classic frame must not pay that, and a
        // stale true would keep writing into a list nobody reads.
        lightweight_frame_ = false;
    }

    std::vector<Body *> query_aabb_impl(const AABB &area, bool synchronize) const {
        std::vector<Body *> result;
        if (!config_.enable_broadphase) {
            for (const auto &body : bodies_)
                if (body_aabb(*body).overlaps(area))
                    result.push_back(body.get());
            return result;
        }
        // Forced: these calls can arrive between steps, after a public write.
        if (synchronize)
            sync_broadphase(true);
        if (query_stamp_.size() != bodies_.size()) {
            query_stamp_.assign(bodies_.size(), 0);
            query_stamp_value_ = 0;
        }
        ++query_stamp_value_;
        const std::uint32_t stamp = std::uint32_t(query_stamp_value_);
        tree_.query(area, 0.0f, [&](std::uint32_t payload) {
            // One body can own several proxies, so a hit has to be reported once.
            const std::size_t index = proxies_[payload].body;
            if (index >= bodies_.size() || query_stamp_[index] == stamp)
                return;
            query_stamp_[index] = stamp;
            if (body_aabb(*bodies_[index]).overlaps(area))
                result.push_back(bodies_[index].get());
        });
        return result;
    }
    std::optional<RaycastHit>
    raycast_impl(Vec2 origin, Vec2 direction, float max_distance, bool synchronize) const {
        direction = direction.normalized();
        if (direction.length_squared() == 0 || max_distance < 0)
            return std::nullopt;
        std::optional<RaycastHit> best;
        auto consider = [&](std::size_t index, const Shape &shape, const Transform &t) {
            if (auto hit = ray_shape(origin, direction, max_distance, shape, t, index))
                if (!best || hit->distance < best->distance)
                    best = hit;
        };
        if (!config_.enable_broadphase) {
            for (std::size_t i = 0; i < bodies_.size(); ++i) {
                const auto &body = *bodies_[i];
                if (body.use_default_shape)
                    consider(i, body.shape, body.transform);
                else
                    for (const auto &fixture : body.fixtures)
                        consider(i, fixture->shape, fixture_transform(*fixture));
            }
            return best;
        }
        // Forced: a ray cast can arrive between steps, after a public write.
        if (synchronize)
            sync_broadphase(true);
        tree_.raycast_clipped(origin, direction, max_distance, [&](std::uint32_t payload, float entry) {
            // Everything behind the closest exact hit can be pruned. The tree's
            // entry distance is measured on the fat box, so it never exceeds the
            // exact distance of any fixture filed under that proxy.
            if (best && entry > best->distance)
                return best->distance;
            const Proxy &proxy = proxies_[payload];
            const std::size_t index = proxy.body;
            if (index >= bodies_.size())
                return max_distance;
            if (proxy.fixture == kNoFixture)
                consider(index, bodies_[index]->shape, bodies_[index]->transform);
            else {
                const Fixture &fixture = *bodies_[index]->fixtures[proxy.fixture];
                consider(index, fixture.shape, fixture_transform(fixture));
            }
            return best ? best->distance : max_distance;
        });
        return best;
    }

    CcdStatistics ccd_statistics_{};
    // Per-frame total across the integration windows; see `accumulate`.
    CcdStatistics ccd_frame_totals_{};
    CcdWorkspace ccd_workspace_;
    std::vector<CcdMotion> ccd_motions_;
    std::vector<Fixture> ccd_legacy_;
    // Per-body staleness for the CCD view. Rebuilding every body's collider list
    // on every step is pure bookkeeping for a world that is mostly parked, and
    // it is O(bodies) in a path that otherwise only touches what moves: eight
    // thousand static obstacles turned 1.6 ms of CCD into 789 ms over a
    // 300-frame run. A body's view is rebuilt when the broad phase or the edit
    // registry reports a change it caches, so the cost follows what changed.
    std::vector<unsigned char> ccd_view_stale_;
    // Slot of a default-shape body's stand-in Fixture in `ccd_legacy_`. Slots
    // are stable so the pointers stored in the collider list stay valid across
    // steps; the slot map is only reset when the body set itself changes.
    std::vector<std::uint32_t> ccd_legacy_slot_;
    std::size_t ccd_legacy_slots_{0};
    // `sync_broadphase` is const and is what discovers a changed body set, so
    // this flag is written from a const context.
    mutable bool ccd_view_invalid_{true};
    std::vector<std::uint32_t> ccd_moved_stamp_;
    std::uint32_t ccd_moved_epoch_{0};
    bool ccd_all_moved_{true};
    // Bodies moved by the lightweight substep's own integration and position
    // passes, collected per frame: each slot appears at most once per frame.
    // Two consumers, both per substep: the proxies and candidate pairs of the
    // movers are re-filed (so a pair coming into speculative range mid-frame is
    // discovered, and the next frame's build recognises the frame's own motion
    // as ordinary engine writes), and the pairs that moved are offered an
    // in-place manifold refresh.
    std::vector<std::size_t> lightweight_moved_;
    std::vector<std::uint32_t> lightweight_moved_stamp_;
    std::uint32_t lightweight_moved_epoch_{0};
    bool lightweight_frame_{false};
    // Set when a substep's own pair refresh added or removed a candidate pair.
    // The re-file above has already snapshotted the movers' new pose, so the
    // next frame's registry scan reports them as unmoved and the memo answer
    // alone would call the world unchanged -- this flag is what makes the
    // frame-start build rebuild and turn the new pair into a constraint (or
    // retire the constraint of a pair that separated). Consumed by
    // `build_constraints`.
    bool pairs_changed_offline_{false};
    void mark_lightweight_moved(std::size_t slot) {
        if (slot >= lightweight_moved_stamp_.size())
            return;
        if (lightweight_moved_stamp_[slot] == lightweight_moved_epoch_)
            return;
        lightweight_moved_stamp_[slot] = lightweight_moved_epoch_;
        lightweight_moved_.push_back(slot);
    }
    void step_continuous(float dt) {
        auto &motions = ccd_motions_;
        auto &legacy = ccd_legacy_;
        const std::size_t count = bodies_.size();
        sync_broadphase();
        const bool rebuild_all =
            ccd_view_invalid_ || motions.size() != count || ccd_view_stale_.size() != count;
        if (rebuild_all) {
            ccd_view_invalid_ = false;
            ccd_legacy_slots_ = 0;
            legacy.clear();
            ccd_legacy_slot_.assign(count, std::uint32_t(-1));
            ccd_view_stale_.assign(count, 1);
            motions.clear();
            motions.resize(count);
        } else {
            for (std::size_t index : edited_bodies_)
                if (index < ccd_view_stale_.size())
                    ccd_view_stale_[index] = 1;
            for (std::size_t index : dirty_bodies_)
                if (index < ccd_view_stale_.size())
                    ccd_view_stale_[index] = 1;
        }
        legacy.reserve(count);
        for (std::size_t index = 0; index < count; ++index) {
            auto &motion = motions[index];
            const bool stale = ccd_view_stale_[index] != 0;
            if (!stale && !motion.dynamic && !motion.kinematic)
                continue;
            Body &body = *bodies_[index];
            motion.transform = &body.transform;
            motion.velocity = &body.velocity;
            motion.angular_velocity = &body.angular_velocity;
            motion.sleeping = &body.sleeping;
            motion.sleep_counter = &body.sleep_counter;
            motion.local_center = body.local_center;
            motion.inverse_mass = body.type == BodyType::Dynamic ? body.inverse_mass : 0;
            motion.inverse_inertia =
                body.type == BodyType::Dynamic && !body.fixed_rotation ? body.inverse_inertia : 0;
            motion.dynamic = body.type == BodyType::Dynamic;
            motion.kinematic = body.type == BodyType::Kinematic;
            motion.bullet = body.bullet;
            if (!stale)
                continue;
            ccd_view_stale_[index] = 0;
            motion.colliders.clear();
            auto append = [&](Fixture &f) {
                motion.colliders.push_back({&f.shape, f.local, f.material.friction,
                                            f.material.restitution, f.restitution_threshold,
                                            f.collision_group, f.collision_mask, f.trigger, &f});
            };
            if (body.use_default_shape) {
                if (ccd_legacy_slot_[index] == std::uint32_t(-1))
                    ccd_legacy_slot_[index] = std::uint32_t(ccd_legacy_slots_++);
                const std::size_t slot = ccd_legacy_slot_[index];
                if (legacy.size() <= slot)
                    legacy.resize(slot + 1);
                Fixture &f = legacy[slot];
                f.body = &body;
                f.shape = body.shape;
                f.local = {};
                f.material = body.material;
                f.trigger = body.trigger;
                f.collision_group = body.collision_group;
                f.collision_mask = body.collision_mask;
                f.restitution_threshold = 0;
                append(f);
            } else
                for (auto &fixture : body.fixtures)
                    append(*fixture);
        }
        legacy.resize(ccd_legacy_slots_);
        bool stationary_changed = rebuild_all;
        if (!stationary_changed)
            for (std::size_t index : edited_bodies_)
                if (index < count && bodies_[index]->type == BodyType::Static) {
                    stationary_changed = true;
                    break;
                }
        ccd_statistics_ = advance_continuous_impl(
            motions, dt, config_.ccd,
            [&](const CcdCollider &a, const CcdCollider &b) {
                return allowed(*static_cast<Fixture *>(a.tag), *static_cast<Fixture *>(b.tag));
            },
            [&](const CcdCollider &a, const CcdCollider &b, const SweepHit &) {
                auto *fa = static_cast<Fixture *>(a.tag);
                auto *fb = static_cast<Fixture *>(b.tag);
                if (fa->body->use_default_shape || fb->body->use_default_shape)
                    return;
                if (insert_active_contact({fa, fb}) && on_contact)
                    on_contact(*fa, *fb, true);
            },
            &ccd_workspace_, stationary_changed);
        if (!config_.track_direct_field_writes) {
            for (std::size_t i : ccd_workspace_.active)
                if (i < count)
                    engine_mutations_.mark(std::uint32_t(i));
        }
        ccd_all_moved_ = ccd_statistics_.impacts > 0 || ccd_statistics_.limited;
        if (!ccd_all_moved_) {
            if (ccd_moved_stamp_.size() != count) {
                ccd_moved_stamp_.assign(count, 0);
                ccd_moved_epoch_ = 0;
            }
            if (++ccd_moved_epoch_ == 0) {
                std::fill(ccd_moved_stamp_.begin(), ccd_moved_stamp_.end(), 0);
                ++ccd_moved_epoch_;
            }
            for (std::size_t i : ccd_workspace_.active)
                if (i < count)
                    ccd_moved_stamp_[i] = ccd_moved_epoch_;
        }
    }
