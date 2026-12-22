#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    struct IdleMover {
        std::uint32_t slot;
        Transform end;
    };
    std::vector<IdleMover> idle_movers_;

    bool idle_possible_{};
    bool collect_idle_motion(const Body &b) {
        if (b.type == BodyType::Static) return true;
        const bool moving = b.velocity.x != 0 || b.velocity.y != 0 || b.angular_velocity != 0;
        if (b.type == BodyType::Dynamic)
            return b.sleeping && !moving && b.force.x == 0 && b.force.y == 0 && b.torque == 0;
        if (!moving) return true;
        if (!b.use_default_shape || b.local_center != Vec2{} || b.angular_velocity != 0)
            return false;
        idle_movers_.push_back({b.slot, b.transform});
        return true;
    }

    // A moving platform need not wake the full contact pipeline. Prove
    // separation over the entire step before committing any transforms.
    bool advance_sleeping_world(float dt, int substeps) {
        if (!idle_possible_) return false;
        if (!config_.track_direct_field_writes) {
            if (nonstatic_slots_valid_) {
                for (std::uint32_t slot : nonstatic_slots_)
                    if (slot < bodies_.size() && !collect_idle_motion(*bodies_[slot]))
                        return false;
            } else {
                for (const auto &p : bodies_)
                    if (!collect_idle_motion(*p)) return false;
            }
        }
        if (idle_movers_.empty()) return true;
        if (substeps != 1 || config_.adaptive.enabled || !config_.enable_broadphase ||
            on_pre_solve || on_post_solve)
            return false;
        if (detected_revision_ != broadphase_revision_) return false;
        const float margin = fat_margin();
        AABB previous{};
        bool first = true;
        for (auto &m : idle_movers_) {
            const Body &b = *bodies_[m.slot];
            m.end.position += b.velocity * dt;
            if (!neighbors_[m.slot].empty()) return false;
            const AABB sweep = ccd_detail::tight_swept_bounds(
                b.shape, {b.transform, m.end}, std::max(margin, config_.ccd.tolerance));
            // Start poses alone cannot rule out two paths crossing. A union
            // of prior sweeps is conservative and keeps this test linear.
            if (!first && previous.overlaps(sweep)) return false;
            previous = first ? sweep : merged(previous, sweep);
            first = false;
            bool blocked = false;
            tree_.query_fat(sweep, [&](std::uint32_t proxy) {
                blocked |= proxies_[proxy].body != m.slot;
            });
            if (blocked) return false;
        }
        for (const auto &m : idle_movers_) {
            bodies_[m.slot]->transform = m.end;
            if (config_.track_direct_field_writes) edit_states_[m.slot].transform = m.end;
            if (refresh_body_proxies(m.slot, margin, false)) refresh_fat_neighbors(m.slot);
        }
        // The sweeps prove no tight pair changed. Keep both query trees
        // current, including the obstacles used by later position solves.
        synced_motion_ = ++motion_epoch_;
        detected_revision_ = ++broadphase_revision_;
        broadphase_changed_ = false;
        edited_bodies_.clear();
        edit_flags_.clear();
        sync_obstacles(true);
        step_statistics_.isolated_kinematics = idle_movers_.size();
        return true;
    }

    // One integration/solve window of `step()`.
    //
    // Forces remain constant over the frame and are integrated using each
    // window's dt. Clear the accumulators only after the final integration.
    // `last` marks the window that publishes contact and trigger transitions,
    // which are still reported once per frame.
    //
    // Single detection retains its manifolds through integration. A new TOI
    // pair or a limited sweep refreshes them before the position solve.
    void advance(float dt, bool first, bool last) {
        bool has_event_bodies = nonstatic_slots_valid_ && (static_event_body_count_ > 0);
        bool any_moving_kinematic = false;
        bool any_bullet_active = false;
        auto prep_body = [&](Body &b) {
            if (b.type == BodyType::Static) {
                has_event_bodies |= !b.use_default_shape || b.trigger;
                return;
            }
            sync_ccd_properties(b);
            has_event_bodies |= !b.use_default_shape || b.trigger;
            if (b.type == BodyType::Kinematic) {
                any_moving_kinematic |=
                    (b.velocity.x != 0.0f || b.velocity.y != 0.0f || b.angular_velocity != 0.0f);
                return;
            }
            if (first) {
                if (b.sleeping &&
                    (b.force.length_squared() > 0 || b.torque != 0 ||
                     b.velocity.length_squared() > 0 || b.angular_velocity != 0))
                    b.wake();
            }
            if (b.is_dynamic()) {
                any_dynamic_awake_this_step_ = true;
                any_bullet_active |= b.bullet;
                b.velocity += (config_.gravity + b.force * b.inverse_mass) * dt;
                b.angular_velocity += b.torque * b.inverse_inertia * dt;
            }
            if (last) {
                b.force = {};
                b.torque = 0;
            }
            if (b.is_dynamic()) {
                b.velocity *= std::max(0.0f, 1.0f - b.linear_damping * dt);
                b.angular_velocity *= std::max(0.0f, 1.0f - b.angular_damping * dt);
            }
            if (b.fixed_rotation)
                b.angular_velocity = 0;
        };
        if (nonstatic_slots_valid_) {
            for (std::uint32_t slot : nonstatic_slots_)
                prep_body(*bodies_[slot]);
        } else {
            for (auto &p : bodies_)
                prep_body(*p);
        }
        // Resting contacts absorb gravity before CCD sees them as new impacts.
        // Joints warm start alongside them: applying the previous window's
        // accumulated impulse up front is what turns a hinge chain from soft to
        // rigid.
        for (auto &joint : joints_)
            joint->warm_start();
        build_constraints(dt, true);
        build_solver_islands();
        solve_velocities(dt, VelocityPass::Initial);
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
        bool stationary = false;
        if (!any_dynamic_awake_this_step_ && !any_moving_kinematic) {
            auto is_idle = [](const Body &b) {
                return (b.type != BodyType::Dynamic || b.sleeping) &&
                       (b.type != BodyType::Kinematic ||
                        (b.velocity.length_squared() == 0 && b.angular_velocity == 0));
            };
            if (nonstatic_slots_valid_) {
                stationary = true;
                for (std::uint32_t slot : nonstatic_slots_) {
                    if (!is_idle(*bodies_[slot])) { stationary = false; break; }
                }
            } else {
                stationary = std::all_of(bodies_.begin(), bodies_.end(),
                                         [&](const auto &b) { return is_idle(*b); });
            }
        }
        // `step_continuous` publishes its own counters, so a frame with several
        // windows needs to fold them together rather than let the last window
        // overwrite the rest. With one window this is an identity.
        if (first)
            ccd_frame_totals_ = {};
        const bool want_events =
            has_event_bodies || !active_contacts_.empty() || !active_triggers_.empty();
        bool integrated_without_detection = false;
        if (stationary) {
            CcdStatistics idle;
            idle.advanced_time = dt;
            ccd_frame_totals_.accumulate(idle);
            ccd_statistics_ = ccd_frame_totals_;
            ++step_statistics_.stationary_steps;
        } else if (!config_.ccd.enabled || (config_.ccd.bullets_only && !any_bullet_active)) {
            bool moved = false;
            auto integrate_one = [&](Body &b) {
                if (b.is_dynamic() || b.type == BodyType::Kinematic) {
                    if (b.velocity.x == 0.0f && b.velocity.y == 0.0f &&
                        b.angular_velocity == 0.0f)
                        return;
                    b.transform.position += b.velocity * dt;
                    if (b.angular_velocity != 0.0f)
                        b.rotate_by(b.angular_velocity * dt);
                    moved = true;
                    if (!config_.track_direct_field_writes)
                        engine_mutations_.mark(b.slot);
                }
            };
            if (nonstatic_slots_valid_) {
                for (std::uint32_t slot : nonstatic_slots_)
                    integrate_one(*bodies_[slot]);
            } else {
                for (auto &p : bodies_)
                    integrate_one(*p);
            }
            CcdStatistics disc;
            disc.advanced_time = dt;
            ccd_frame_totals_.accumulate(disc);
            ccd_statistics_ = ccd_frame_totals_;
            ++motion_epoch_;
            if (!config_.single_detect) {
                build_constraints(dt, false, false);
                build_solver_islands();
                solve_velocities(dt, VelocityPass::PostIntegration);
            } else if (moved) {
                integrated_without_detection = true;
                contacts_stale_ = true;
            }
        } else {
            auto ccd_start = detail_clock();
            const bool refresh = step_continuous(dt);
            step_statistics_.ccd_ms += milliseconds(ccd_start);
            ccd_frame_totals_.accumulate(ccd_statistics_);
            ccd_statistics_ = ccd_frame_totals_;
            // Integration moved bodies, so the broad-phase snapshot scan has to
            // run again before anyone may claim the contacts are unchanged.
            ++motion_epoch_;
            if (!config_.single_detect || refresh) {
                build_constraints(dt, false, refresh);
                build_solver_islands();
                solve_velocities(dt, VelocityPass::PostIntegration);
            } else if (!ccd_workspace_.active.empty()) {
                integrated_without_detection = true;
                contacts_stale_ = true;
            }
        }
        // Check the post-integration pose before event queries can consume
        // the mover list. Without this proof the next step must rebuild.
        if (last && integrated_without_detection && !any_dynamic_awake_this_step_ &&
            any_moving_kinematic && joints_.empty() && active_constraints_.empty() &&
            config_.enable_broadphase && !on_pre_solve && contacts_unchanged(dt)) {
            contacts_stale_ = false;
            note_build(dt);
        }
        // Transitions are a frame-level report: they are published once, from
        // the pose the frame ended in. With a single window this is the same
        // place as before.
        if (last && want_events && (contact_build_ran_ || integrated_without_detection))
            publish_events(!integrated_without_detection);
        // Kinematics have been integrated by now, so this is the pose the
        // position solver will see. Static obstacles are re-filed once and then
        // never touched again.
        auto obstacle_start = detail_clock();
        sync_obstacles(true);
        step_statistics_.cache_ms += milliseconds(obstacle_start);
        solve_positions(dt, false);
    }
    bool solve_positions(float dt, bool lightweight) {
        bool joint_moved = false;
        const auto initial_corrections = step_statistics_.position_corrections;
        auto position_start = detail_clock();
        const bool guard_joints =
            config_.ccd.enabled && !config_.ccd.bullets_only && obstacle_tree_.size() > 0;
        for (const SolverIsland &island : solver_islands_) {
            const bool jointed = island.joint_begin != island.joint_end;
            int sweeps = config_.position_iterations;
            if (sweeps <= 0) {
                sweeps = lightweight ? std::min(config_.solver_iterations, 3)
                                     : (sweeps < 0 && !jointed ? std::min(config_.solver_iterations, 4)
                                                               : config_.solver_iterations);
            }
            // Joints consume intermediate poses directly. Independent contacts
            // and small substep corrections cannot amortize the pose buffer.
            const bool buffered = (lightweight || config_.substeps <= 1) && !jointed && config_.contact_hertz <= 0 &&
                                  island.constraint_end - island.constraint_begin > 1;
            if (buffered) {
                prepare_position_bodies(island);
                buffered_relaxation_ = config_.position_relaxation;
                // Preserve the first-order correction budget when the automatic
                // cap trades many small corrections for fewer sweeps.
                if (config_.position_iterations < 0 && sweeps < config_.solver_iterations)
                    buffered_relaxation_ *= float(config_.solver_iterations) / float(sweeps);
            }
            for (int iteration = 0; iteration < sweeps; ++iteration) {
                const auto corrections_before = step_statistics_.position_corrections;
                bool repeat_joints = false;
                // Springs fold their whole response into solve(), so they only
                // need the velocity pass; everything else projects its position
                // error here, after the integration has already happened.
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    auto &joint = *joints_[island_joints_[k]];
                    if (joint.spring_stiffness > 0)
                        continue;
                    auto ta = joint.a->transform, tb = joint.b->transform;
                    if (joint.kind == JointKind::Hinge)
                        static_cast<HingeJoint &>(joint).solve_position_fast();
                    else
                        joint.solve_position(dt);
                    if (guard_joints) {
                        if (joint.a->is_dynamic() && !same_transform(ta, joint.a->transform))
                            guard_projection(*joint.a, ta, body_projection_radius(joint.a->slot));
                        if (joint.b->is_dynamic() && !same_transform(tb, joint.b->transform))
                            guard_projection(*joint.b, tb, body_projection_radius(joint.b->slot));
                    }
                    // A hinge projection is a pure function of the two poses.
                    // A full unchanged sweep cannot make further progress.
                    const bool moved = !same_transform(ta, joint.a->transform) ||
                                       !same_transform(tb, joint.b->transform);
                    repeat_joints |= moved || joint.kind != JointKind::Hinge;
                    joint_moved |= lightweight && moved;
                    if (!config_.track_direct_field_writes) {
                        if (joint.a->is_dynamic())
                            engine_mutations_.mark(joint.a->slot);
                        if (joint.b->is_dynamic())
                            engine_mutations_.mark(joint.b->slot);
                    }
                }
                if (buffered) {
                    for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                        solve_position<true>(constraints_[island_constraints_[k]], lightweight || iteration + 1 == sweeps);
                } else if (config_.contact_hertz <= 0)
                    for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                        solve_position(constraints_[island_constraints_[k]]);
                if (!repeat_joints && step_statistics_.position_corrections == corrections_before)
                    break;
            }
            if (buffered) finish_position_bodies();
        }
        step_statistics_.position_ms += milliseconds(position_start);
        return joint_moved || initial_corrections != step_statistics_.position_corrections;
    }
    bool solve_positions_subset(const std::vector<std::size_t> &island_indices, float dt,
                                bool lightweight) {
        if (island_indices.empty()) return false;
        bool joint_moved = false;
        const auto initial_corrections = step_statistics_.position_corrections;
        auto position_start = detail_clock();
        const bool guard_joints =
            config_.ccd.enabled && !config_.ccd.bullets_only && obstacle_tree_.size() > 0;
        for (std::size_t idx : island_indices) {
            const SolverIsland &island = solver_islands_[idx];
            const bool jointed = island.joint_begin != island.joint_end;
            int sweeps = config_.position_iterations;
            if (sweeps <= 0) {
                sweeps = lightweight ? std::min(config_.solver_iterations, 3)
                                     : (sweeps < 0 && !jointed ? std::min(config_.solver_iterations, 4)
                                                               : config_.solver_iterations);
            }
            const bool buffered = (lightweight || config_.substeps <= 1) && !jointed &&
                                  config_.contact_hertz <= 0 &&
                                  island.constraint_end - island.constraint_begin > 1;
            if (buffered) {
                prepare_position_bodies(island);
                buffered_relaxation_ = config_.position_relaxation;
                if (config_.position_iterations < 0 && sweeps < config_.solver_iterations)
                    buffered_relaxation_ *= float(config_.solver_iterations) / float(sweeps);
            }
            for (int iteration = 0; iteration < sweeps; ++iteration) {
                const auto corrections_before = step_statistics_.position_corrections;
                for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                    auto &joint = *joints_[island_joints_[k]];
                    if (joint.spring_stiffness > 0)
                        continue;
                    auto ta = joint.a->transform, tb = joint.b->transform;
                    if (joint.kind == JointKind::Hinge)
                        static_cast<HingeJoint &>(joint).solve_position_fast();
                    else
                        joint.solve_position(dt);
                    if (guard_joints) {
                        if (joint.a->is_dynamic() && !same_transform(ta, joint.a->transform))
                            guard_projection(*joint.a, ta, body_projection_radius(joint.a->slot));
                        if (joint.b->is_dynamic() && !same_transform(tb, joint.b->transform))
                            guard_projection(*joint.b, tb, body_projection_radius(joint.b->slot));
                    }
                    if (lightweight && (!same_transform(ta, joint.a->transform) ||
                                        !same_transform(tb, joint.b->transform)))
                        joint_moved = true;
                    if (!config_.track_direct_field_writes) {
                        if (joint.a->is_dynamic())
                            engine_mutations_.mark(joint.a->slot);
                        if (joint.b->is_dynamic())
                            engine_mutations_.mark(joint.b->slot);
                    }
                }
                if (buffered) {
                    for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                        solve_position<true>(constraints_[island_constraints_[k]],
                                             lightweight || iteration + 1 == sweeps);
                } else if (config_.contact_hertz <= 0)
                    for (std::size_t k = island.constraint_begin; k < island.constraint_end; ++k)
                        solve_position(constraints_[island_constraints_[k]]);
                if (!jointed && step_statistics_.position_corrections == corrections_before)
                    break;
            }
            if (buffered) finish_position_bodies();
        }
        step_statistics_.position_ms += milliseconds(position_start);
        return joint_moved || initial_corrections != step_statistics_.position_corrections;
    }
    // Lightweight sub-stepping builds contact manifolds and solver islands
    // once per frame. Moving obstacles are refiled at their new poses. Each
    // substep performs force integration, velocity solve, position advance and
    // either soft unbiased velocity relaxation (`contact_hertz > 0`) or a
    // compact local-anchor position pass. CCD checks the solved velocities.
    void advance_lightweight(float dt, int substeps) {
        const float window = dt / float(substeps);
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
        // Build contacts, islands and obstacle index once for the frame.
        build_constraints(window, true);
        apply_warm_start();
        build_solver_islands();
        auto obstacle_start = detail_clock();
        sync_obstacles();
        step_statistics_.cache_ms += milliseconds(obstacle_start);
        ccd_frame_totals_ = {};
        bool any_moved_this_frame = false;
        const int relax_iterations =
            config_.relaxation_iterations > 0 ? config_.relaxation_iterations : 1;
        for (int s = 0; s < substeps; ++s) {
            const bool last = (s + 1 == substeps);
            for (auto &p : bodies_) {
                if (p->is_dynamic()) {
                    p->velocity += (config_.gravity + p->force * p->inverse_mass) * window;
                    p->angular_velocity += p->torque * p->inverse_inertia * window;
                    p->velocity *= std::max(0.0f, 1.0f - p->linear_damping * window);
                    p->angular_velocity *= std::max(0.0f, 1.0f - p->angular_damping * window);
                    if (p->fixed_rotation)
                        p->angular_velocity = 0;
                }
                if (last) {
                    p->force = {};
                    p->torque = 0;
                }
            }
            // Substep 0 already had its warm start. Later substeps re-apply
            // the single-substep converged impulses so `hot` stays at 1*window
            // rather than accumulating `substeps * window`.
            for (auto &joint : joints_)
                joint->warm_start();
            if (s > 0)
                apply_warm_start();
            solve_velocities(window, VelocityPass::Substep);
            if (!config_.interleave_joints)
                solve_joint_velocities(window);
            // Contact and joint impulses can start a body moving. Decide after
            // both solves and let the CCD broad phase prove which movers are clear.
            const bool any_moving = std::any_of(bodies_.begin(), bodies_.end(), [](const auto &p) {
                return (p->is_dynamic() || p->type == BodyType::Kinematic) &&
                       (p->velocity != Vec2{} || p->angular_velocity != 0);
            });
            bool refresh = false;
            if (!any_moving) {
                CcdStatistics idle;
                idle.advanced_time = window;
                ccd_frame_totals_.accumulate(idle);
                ++step_statistics_.stationary_steps;
            } else if (config_.ccd.enabled) {
                auto ccd_start = detail_clock();
                refresh = step_continuous(window);
                step_statistics_.ccd_ms += milliseconds(ccd_start);
                ccd_frame_totals_.accumulate(ccd_statistics_);
                any_moved_this_frame = true;
            } else {
                for (auto &p : bodies_) {
                    if (p->is_dynamic() || p->type == BodyType::Kinematic) {
                        if (p->velocity.x == 0 && p->velocity.y == 0 && p->angular_velocity == 0)
                            continue;
                        p->transform.position += p->velocity * window;
                        if (p->angular_velocity != 0)
                            p->rotate_by(p->angular_velocity * window);
                        any_moved_this_frame = true;
                        if (!config_.track_direct_field_writes)
                            engine_mutations_.mark(p->slot);
                    }
                }
                CcdStatistics disc;
                disc.advanced_time = window;
                ccd_frame_totals_.accumulate(disc);
            }
            if (any_moving) {
                ++motion_epoch_;
                if (moving_obstacle) sync_obstacles();
            }
            if (refresh) {
                contacts_stale_ = true;
                build_constraints(window, false, true);
                build_solver_islands();
                solve_velocities(window, VelocityPass::PostIntegration);
            }
            if (config_.contact_hertz > 0) {
                solve_velocities(window, VelocityPass::Relaxation, relax_iterations);
                if (!config_.interleave_joints)
                    solve_joint_velocities(window, relax_iterations);
            } else {
                any_moved_this_frame |= solve_positions(window, true);
            }
        }
        ccd_statistics_ = ccd_frame_totals_;
        ++motion_epoch_;
        contact_build_ran_ = true;
        // CCD or event queries may have synced intermediate poses since the
        // single detection pass. Revalidate those manifolds on the next frame.
        if (any_moved_this_frame) contacts_stale_ = true;
        if (has_event_bodies || !active_contacts_.empty() || !active_triggers_.empty())
            publish_events(false);
    }
    void publish_events(bool use_detected_solids) {
        auto event_start = detail_clock();
        current_triggers_.clear();
        current_contacts_.clear();
        for_each_candidate_pair([&](std::size_t i, std::size_t j) {
            Body &a = *bodies_[i];
            Body &b = *bodies_[j];
            visit_pair_views(a, b, [&](const FixtureView &fa, const FixtureView &fb) {
                if ((!fa.fixture || !fb.fixture) && !fa.trigger && !fb.trigger)
                    return; // Legacy solid bodies have no fixture contact events.
                Contact c;
                if (!allowed(fa, fb))
                    return;
                const ContactKey key_ab = contact_key(fa, fb);
                const bool solid = !fa.trigger && !fb.trigger;
                bool touching;
                if (use_detected_solids && solid) {
                    if (config_.single_detect) {
                        const auto *pair = contact_cache_.find(key_ab);
                        touching = pair && pair->c.a && pair->c.event_contact;
                    } else {
                        touching = std::binary_search(solid_contacts_.begin(), solid_contacts_.end(), key_ab);
                    }
                } else {
                    const auto ta = fixture_transform_view(fa), tb = fixture_transform_view(fb);
                    touching = test(*fa.shape, ta, *fb.shape, tb, c);
                    if (!touching && solid && config_.ccd.enabled &&
                        ccd_detail::supported(*fa.shape) && ccd_detail::supported(*fb.shape))
                        touching = ccd_detail::separation(*fa.shape, ta, *fb.shape, tb).distance <=
                                   2 * config_.ccd.tolerance;
                }
                if (!touching)
                    return;
                if (!contact_cache_.contains(key_ab)) {
                    if (fa.body->type == BodyType::Dynamic && fa.body->sleeping)
                        fa.body->wake();
                    if (fb.body->type == BodyType::Dynamic && fb.body->sleeping)
                        fb.body->wake();
                }
                if (a.use_default_shape && b.use_default_shape) {
                    if (fa.trigger || fb.trigger)
                        current_triggers_.push_back(pair_key(i, j));
                } else if (fa.fixture && fb.fixture) {
                    auto key = std::make_pair(fa.fixture, fb.fixture);
                    current_contacts_.push_back(key);
                    if (insert_active_contact(key) && on_contact)
                        on_contact(*fa.fixture, *fb.fixture, true);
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
        const auto elapsed = milliseconds(event_start);
        step_statistics_.events_ms += elapsed;
        step_statistics_.detection_ms += elapsed;
    }

    std::vector<Body *> query_aabb_impl(const AABB &area, bool synchronize,
                                        const QueryFilter &filter = {}) const {
        std::vector<Body *> result;
        auto matches_body = [&](const Body &b) -> bool {
            if (b.use_default_shape) {
                return compute_aabb(b.shape, b.transform).overlaps(area) &&
                       (!filter || filter(b, nullptr));
            }
            for (const auto &f : b.fixtures) {
                if (compute_aabb(f->shape, fixture_transform(*f)).overlaps(area) &&
                    (!filter || filter(b, f.get())))
                    return true;
            }
            return false;
        };
        if (!config_.enable_broadphase) {
            for (const auto &body : bodies_)
                if (matches_body(*body))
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
            // One body can own several proxies; test filter + overlap on the
            // same fixture before stamping the body as reported.
            const auto &proxy = proxies_[payload];
            const std::size_t index = proxy.body;
            if (index >= bodies_.size() || query_stamp_[index] == stamp)
                return;
            const Body &b = *bodies_[index];
            bool hit = false;
            if (proxy.fixture == kNoFixture) {
                hit = compute_aabb(b.shape, b.transform).overlaps(area) &&
                      (!filter || filter(b, nullptr));
            } else if (proxy.fixture < b.fixtures.size()) {
                const Fixture &f = *b.fixtures[proxy.fixture];
                hit = compute_aabb(f.shape, fixture_transform(f)).overlaps(area) &&
                      (!filter || filter(b, &f));
            }
            if (hit) {
                query_stamp_[index] = stamp;
                result.push_back(bodies_[index].get());
            }
        });
        return result;
    }
    std::optional<RaycastHit>
    raycast_impl(Vec2 origin, Vec2 direction, float max_distance, bool synchronize,
                 const QueryFilter &filter = {}) const {
        direction = direction.normalized();
        if (direction.length_squared() == 0 || max_distance < 0)
            return std::nullopt;
        const bool parallel_x = std::abs(direction.x) < 1.0e-8f;
        const bool parallel_y = std::abs(direction.y) < 1.0e-8f;
        const float inv_x = parallel_x ? 0.0f : 1.0f / direction.x;
        const float inv_y = parallel_y ? 0.0f : 1.0f / direction.y;
        std::optional<RaycastHit> best;
        auto consider = [&](std::size_t index, const Shape &shape, const Transform &t,
                            const Fixture *fixture) {
            if (filter && !filter(*bodies_[index], fixture))
                return;
            const float limit = best ? best->distance : max_distance;
            std::optional<RaycastHit> hit;
            if (std::holds_alternative<Box>(shape) || std::holds_alternative<Circle>(shape))
                hit = ray_shape_unit_fast(origin, direction, inv_x, inv_y, parallel_x, parallel_y,
                                          limit, shape, t, index);
            else
                hit = ray_shape_unit(origin, direction, limit, shape, t, index);
            if (hit && (!best || hit->distance < best->distance))
                best = hit;
        };
        if (!config_.enable_broadphase) {
            for (std::size_t i = 0; i < bodies_.size(); ++i) {
                const auto &body = *bodies_[i];
                if (body.use_default_shape)
                    consider(i, body.shape, body.transform, nullptr);
                else
                    for (const auto &fixture : body.fixtures)
                        consider(i, fixture->shape, fixture_transform(*fixture), fixture.get());
            }
            return best;
        }
        // Forced: a ray cast can arrive between steps, after a public write.
        if (synchronize)
            sync_broadphase(true);
        if (all_bodies_static_ && nonstatic_slots_valid_) {
            ensure_static_bvh();
            static_bvh_.raycast_clipped(
                origin, inv_x, inv_y, parallel_x, parallel_y, max_distance,
                [&](std::uint32_t index, std::uint32_t fixture_idx, float entry) {
                    if (best && entry > best->distance)
                        return best->distance;
                    if (index >= bodies_.size())
                        return max_distance;
                    if (fixture_idx == kNoFixture)
                        consider(index, bodies_[index]->shape, bodies_[index]->transform, nullptr);
                    else {
                        const Fixture &fixture = *bodies_[index]->fixtures[fixture_idx];
                        consider(index, fixture.shape, fixture_transform(fixture), &fixture);
                    }
                    return best ? best->distance : max_distance;
                });
            return best;
        }
        tree_.raycast_clipped_precomputed(
            origin, inv_x, inv_y, parallel_x, parallel_y, max_distance,
            [&](std::uint32_t payload, float entry) {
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
                    consider(index, bodies_[index]->shape, bodies_[index]->transform, nullptr);
                else {
                    const Fixture &fixture = *bodies_[index]->fixtures[proxy.fixture];
                    consider(index, fixture.shape, fixture_transform(fixture), &fixture);
                }
                return best ? best->distance : max_distance;
            });
        return best;
    }
    void dispatch_post_solve() {
        for (auto ci : active_constraints_) {
            const auto &c = constraints_[ci];
            float n_sum = 0.0f, t_sum = 0.0f;
            for (int k = 0; k < c.count; ++k) {
                const auto &hot = points_.hot[std::size_t(c.point_begin + k)];
                n_sum += hot.normal_impulse;
                t_sum += hot.tangent_impulse;
            }
            Fixture *fa = c.default_a ? nullptr : reinterpret_cast<Fixture *>(c.key[2]);
            Fixture *fb = c.default_b ? nullptr : reinterpret_cast<Fixture *>(c.key[3]);
            on_post_solve(PostSolveContact{c.a, c.b, fa, fb, c.normal, n_sum, t_sum});
        }
    }
    std::optional<ShapeCastHit>
    shape_cast_impl(const Shape &shape, Transform start, Vec2 translation, float max_fraction,
                    const Body *ignore, bool synchronize, const QueryFilter &filter = {}) const {
        const float max_f = std::clamp(max_fraction, 0.0f, 1.0f);
        if (max_f < 0.0f)
            return std::nullopt;
        const Transform end{start.position + translation * max_f, start.angle};
        const AABB a0 = compute_aabb(shape, start);
        const AABB a1 = compute_aabb(shape, end);
        const AABB swept{{std::min(a0.min.x, a1.min.x), std::min(a0.min.y, a1.min.y)},
                         {std::max(a0.max.x, a1.max.x), std::max(a0.max.y, a1.max.y)}};
        std::optional<ShapeCastHit> best;
        auto consider = [&](std::size_t index, const Shape &target, const Transform &t,
                            const Fixture *fixture) {
            if (ignore && bodies_[index].get() == ignore)
                return;
            if (filter && !filter(*bodies_[index], fixture))
                return;
            Contact initial_contact{};
            if (test(shape, start, target, t, initial_contact)) {
                if (!best || 0.0f < best->fraction)
                    best = ShapeCastHit{index, initial_contact.point, -initial_contact.normal, 0.0f};
                return;
            }
            if (translation.length_squared() <= 1e-12f || max_f <= 0.0f)
                return;
            const auto hit = sweep_shapes(shape, {start, end, {}}, target, {t, t, {}}, config_.ccd);
            if (hit) {
                const float f = hit->fraction * max_f;
                if (!best || f < best->fraction)
                    best = ShapeCastHit{index, hit->point, -hit->normal, f};
            }
        };
        if (!config_.enable_broadphase) {
            for (std::size_t i = 0; i < bodies_.size(); ++i) {
                const auto &body = *bodies_[i];
                if (body.use_default_shape)
                    consider(i, body.shape, body.transform, nullptr);
                else
                    for (const auto &fixture : body.fixtures)
                        consider(i, fixture->shape, fixture_transform(*fixture), fixture.get());
            }
            return best;
        }
        if (synchronize)
            sync_broadphase(true);
        tree_.query(swept, 0.0f, [&](std::uint32_t payload) {
            const Proxy &proxy = proxies_[payload];
            const std::size_t index = proxy.body;
            if (index >= bodies_.size())
                return;
            if (proxy.fixture == kNoFixture)
                consider(index, bodies_[index]->shape, bodies_[index]->transform, nullptr);
            else {
                const Fixture &fixture = *bodies_[index]->fixtures[proxy.fixture];
                consider(index, fixture.shape, fixture_transform(fixture), &fixture);
            }
        });
        return best;
    }
    std::optional<ClosestPointHit>
    closest_point_impl(Vec2 point, float max_distance, const Body *ignore, bool synchronize,
                       const QueryFilter &filter = {}) const {
        if (max_distance < 0.0f)
            return std::nullopt;
        std::optional<ClosestPointHit> best;
        auto consider = [&](std::size_t index, const Shape &target, const Transform &t,
                            const Fixture *fixture) {
            if (ignore && bodies_[index].get() == ignore)
                return;
            if (filter && !filter(*bodies_[index], fixture))
                return;
            const auto hit = closest_point_on_shape(point, target, t, index);
            const float limit = best ? best->distance : max_distance;
            if (hit.distance <= limit && (!best || hit.distance < best->distance))
                best = hit;
        };
        const bool bounded = std::isfinite(max_distance) && max_distance < 1e9f;
        if (!config_.enable_broadphase || !bounded) {
            for (std::size_t i = 0; i < bodies_.size(); ++i) {
                const auto &body = *bodies_[i];
                if (body.use_default_shape)
                    consider(i, body.shape, body.transform, nullptr);
                else
                    for (const auto &fixture : body.fixtures)
                        consider(i, fixture->shape, fixture_transform(*fixture), fixture.get());
            }
            return best;
        }
        if (synchronize)
            sync_broadphase(true);
        const AABB area{{point.x - max_distance, point.y - max_distance},
                        {point.x + max_distance, point.y + max_distance}};
        tree_.query(area, 0.0f, [&](std::uint32_t payload) {
            const Proxy &proxy = proxies_[payload];
            const std::size_t index = proxy.body;
            if (index >= bodies_.size())
                return;
            if (proxy.fixture == kNoFixture)
                consider(index, bodies_[index]->shape, bodies_[index]->transform, nullptr);
            else {
                const Fixture &fixture = *bodies_[index]->fixtures[proxy.fixture];
                consider(index, fixture.shape, fixture_transform(fixture), &fixture);
            }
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
    MutationLog ccd_pending_edits_;
    bool ccd_static_edited_{};
    bool ccd_supports_dirty_{true};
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
    // Set when `advance_lightweight`'s end-of-frame event pass synced the broad
    // phase after bodies moved, snapshotting their final poses so the next
    // frame's `sync_broadphase()` sees no diff. Cleared by `build_constraints`.
    bool contacts_stale_{false};
    bool has_constraint(const Fixture &a, const Fixture &b) const {
        const auto slots = std::pair{a.body->slot, b.body->slot};
        auto it = std::lower_bound(constraints_.begin(), constraints_.end(), slots,
            [](const Constraint &c, const auto &pair) { return pair_before(c, pair.first, pair.second); });
        const auto key = contact_key(a, b);
        for (; it != constraints_.end() && it->a == a.body && it->b == b.body; ++it)
            if (it->key == key) return true;
        return false;
    }
    // The force pass already visits every body. Public mass/bullet edits can
    // affect a sleeping target too; geometry and pointer bindings are separate.
    void sync_ccd_properties(const Body &body) {
        if (ccd_view_invalid_ || body.slot >= ccd_motions_.size()) return;
        auto &m = ccd_motions_[body.slot];
        if (!m.dynamic && !m.kinematic && body.type == BodyType::Static) return;
        set_ccd_properties(m, body);
    }
    static void set_ccd_properties(CcdMotion &m, const Body &body) {
        m.dynamic = body.type == BodyType::Dynamic;
        m.kinematic = body.type == BodyType::Kinematic;
        m.bullet = body.bullet;
        m.local_center = body.local_center;
        m.inverse_mass = m.dynamic ? body.inverse_mass : 0;
        m.inverse_inertia = m.dynamic && !body.fixed_rotation ? body.inverse_inertia : 0;
    }
    bool step_continuous(float dt) {
        bool new_impact = false;
        auto &motions = ccd_motions_;
        auto &legacy = ccd_legacy_;
        const std::size_t count = bodies_.size();
        const bool rebuild_all =
            ccd_view_invalid_ || motions.size() != count;
        if (rebuild_all) {
            ccd_view_invalid_ = false;
            ccd_legacy_slots_ = 0;
            legacy.clear();
            ccd_legacy_slot_.assign(count, std::uint32_t(-1));
            motions.clear();
            motions.resize(count);
        }
        legacy.reserve(count);
        auto bind = [&](std::size_t index) {
            auto &motion = motions[index];
            Body &body = *bodies_[index];
            motion.transform = &body.transform;
            motion.velocity = &body.velocity;
            motion.angular_velocity = &body.angular_velocity;
            motion.sleeping = &body.sleeping;
            motion.sleep_counter = &body.sleep_counter;
            set_ccd_properties(motion, body);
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
        };
        if (rebuild_all) {
            for (std::size_t i = 0; i < count; ++i) bind(i);
        } else {
            for (auto i : ccd_pending_edits_.slots) if (i < count) bind(i);
        }
        if (rebuild_all || ccd_supports_dirty_) {
            for (auto ci : active_constraints_) {
                const auto &c = constraints_[ci];
                if (!c.event_contact) continue;
                if (c.a->type == BodyType::Static) {
                    motions[c.b->slot].support_obstacle = c.a->slot;
                    motions[c.b->slot].support_normal = -c.normal;
                } else if (c.b->type == BodyType::Static) {
                    motions[c.a->slot].support_obstacle = c.b->slot;
                    motions[c.a->slot].support_normal = c.normal;
                }
            }
            ccd_supports_dirty_ = false;
        }
        ccd_pending_edits_.clear();
        legacy.resize(ccd_legacy_slots_);
        bool stationary_changed = rebuild_all || ccd_static_edited_;
        ccd_static_edited_ = false;
        if (!stationary_changed)
            for (std::size_t index : edited_bodies_)
                if (index < count && bodies_[index]->type == BodyType::Static) {
                    stationary_changed = true;
                    break;
                }
        struct CcdPreSolveFilter {
            World &world;
            bool operator()(const CcdCollider &a, const CcdCollider &b) const {
                return world.allowed(*static_cast<Fixture *>(a.tag),
                                     *static_cast<Fixture *>(b.tag));
            }
            bool operator()(const CcdCollider &a, const CcdCollider &b, const SweepHit &hit,
                            float &friction, float &restitution) const {
                if (!world.on_pre_solve)
                    return true;
                const auto &fa = *static_cast<Fixture *>(a.tag);
                const auto &fb = *static_cast<Fixture *>(b.tag);
                PreSolveContact info{
                    fa.body, fb.body,
                    fa.body->use_default_shape ? nullptr : const_cast<Fixture *>(&fa),
                    fb.body->use_default_shape ? nullptr : const_cast<Fixture *>(&fb),
                    hit.normal, hit.point, 0.0f, friction, restitution, true};
                world.on_pre_solve(info);
                friction = std::max(0.0f, info.friction);
                restitution = std::clamp(info.restitution, 0.0f, 1.0f);
                return info.enabled;
            }
        } ccd_filter{*this};
        auto ccd_impact = [&](const CcdCollider &a, const CcdCollider &b, const SweepHit &) {
            auto *fa = static_cast<Fixture *>(a.tag);
            auto *fb = static_cast<Fixture *>(b.tag);
            if (fa->body->slot > fb->body->slot) std::swap(fa, fb);
            if (!new_impact) new_impact = !has_constraint(*fa, *fb);
            if (fa->body->use_default_shape || fb->body->use_default_shape)
                return;
            if (insert_active_contact({fa, fb}) && on_contact)
                on_contact(*fa, *fb, true);
        };
        const auto *nonstatic_ptr = nonstatic_slots_valid_ ? &nonstatic_slots_ : nullptr;
        if (config_.enable_broadphase && !broadphase_dirty_ && body_first_proxy_.size() == count) {
            auto tree_query = [&](const AABB &qbox, auto &&visit) {
                tree_.query(qbox, 0.0f, [&](std::uint32_t payload) {
                    visit(static_cast<std::size_t>(proxies_[payload].body));
                });
            };
            ccd_statistics_ = advance_continuous_impl(
                motions, dt, config_.ccd, ccd_filter, ccd_impact,
                &ccd_workspace_, stationary_changed, nonstatic_ptr, tree_query);
        } else {
            ccd_statistics_ = advance_continuous_impl(
                motions, dt, config_.ccd, ccd_filter, ccd_impact,
                &ccd_workspace_, stationary_changed, nonstatic_ptr);
        }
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
        const bool refresh = new_impact || ccd_statistics_.limited;
        step_statistics_.toi_refresh_windows += refresh;
        return refresh;
    }
