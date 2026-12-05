#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

struct CallbackLock {
    bool &flag;
    explicit CallbackLock(bool &f) : flag(f) { flag = true; }
    ~CallbackLock() { flag = false; }
};

void drop_constraints_for(auto &&pred) {
    bool removed = false;
    for (std::size_t i = 0; i < constraints_.size();) {
        if (pred(constraints_[i])) {
            constraints_[i] = constraints_.back();
            constraints_.pop_back();
            removed = true;
        } else {
            ++i;
        }
    }
    if (removed) {
        active_constraints_.clear();
        for (std::size_t i = 0; i < constraints_.size(); ++i)
            if (constraints_[i].active)
                active_constraints_.push_back(i);
        solver_islands_valid_ = false;
        contacts_stale_ = true;
    }
}

void forget_contacts(const Fixture *fixture) {
    const auto key_ptr = reinterpret_cast<std::uintptr_t>(fixture);
    std::erase_if(active_contacts_, [&](const ContactKey &k) {
        return k[2] == key_ptr || k[3] == key_ptr;
    });
}

void assemble_constraint_from_manifold(std::size_t ia, std::size_t ib,
                                       Fixture *fa, Fixture *fb,
                                       const Manifold &manifold, float dt) {
    Body &a = *bodies_[ia];
    Body &b = *bodies_[ib];
    const Material &ma = fa ? fa->material : a.material;
    const Material &mb = fb ? fb->material : b.material;
    const float rest_thresh = std::min(fa ? fa->restitution_threshold : 1.0f,
                                       fb ? fb->restitution_threshold : 1.0f);

    float friction = std::sqrt(std::max(0.0f, ma.friction * mb.friction));
    float restitution = std::max(ma.restitution, mb.restitution);

    if (on_pre_solve) {
        PreSolveContact pre{};
        pre.body_a = &a;
        pre.body_b = &b;
        pre.fixture_a = fa;
        pre.fixture_b = fb;
        pre.normal = manifold.normal;
        pre.point = manifold.points[0].position;
        pre.separation = -manifold.points[0].penetration;
        pre.friction = friction;
        pre.restitution = restitution;
        pre.enabled = true;
        on_pre_solve(pre);
        if (!pre.enabled)
            return;
        friction = std::max(0.0f, pre.friction);
        restitution = std::clamp(pre.restitution, 0.0f, 1.0f);
    }

    const ContactKey key{
        reinterpret_cast<std::uintptr_t>(&a),
        reinterpret_cast<std::uintptr_t>(&b),
        reinterpret_cast<std::uintptr_t>(fa),
        reinterpret_cast<std::uintptr_t>(fb),
    };

    Constraint c{};
    c.key = key;
    c.body_a = static_cast<std::uint32_t>(ia);
    c.body_b = static_cast<std::uint32_t>(ib);
    c.a = &a;
    c.b = &b;
    c.fixture_a = fa;
    c.fixture_b = fb;
    c.normal = manifold.normal;
    build_tangent_basis(c.normal, c.tangent1, c.tangent2);
    c.friction = friction;
    c.restitution = restitution;
    c.restitution_threshold = rest_thresh;
    c.count = manifold.count;
    c.point_begin = points_.hot.size();
    c.active = (a.is_dynamic() || b.is_dynamic());

    const CachedContact *cached = contact_cache_.find(key);
    const ContactSoftness soft = ContactSoftness::make(config_.contact_hertz, config_.contact_damping_ratio, dt);
    const Vec3 com_a = a.center_of_mass();
    const Vec3 com_b = b.center_of_mass();
    const Mat3 inv_ia = a.world_inverse_inertia_tensor();
    const Mat3 inv_ib = b.world_inverse_inertia_tensor();
    const float ima = (a.type == BodyType::Dynamic && !a.sleeping) ? a.inverse_mass : 0.0f;
    const float imb = (b.type == BodyType::Dynamic && !b.sleeping) ? b.inverse_mass : 0.0f;

    for (int k = 0; k < manifold.count; ++k) {
        const ContactPoint &cp = manifold.points[k];
        ContactPointHot hp{};
        ContactPointCold cold{};
        cold.world_point = cp.position;
        cold.local_a = inv_transform_point(a.transform, cp.position);
        cold.local_b = inv_transform_point(b.transform, cp.position);
        cold.penetration = cp.penetration;
        cold.feature_id = cp.feature_id;

        hp.ra = cp.position - com_a;
        hp.rb = cp.position - com_b;

        auto eff_mass = [&](const Vec3 &dir) -> float {
            const Vec3 ra_d = hp.ra.cross(dir);
            const Vec3 rb_d = hp.rb.cross(dir);
            float denom = ima + imb + ra_d.dot(inv_ia * ra_d) + rb_d.dot(inv_ib * rb_d);
            if (config_.contact_stiffness > 0.0f && dt > 0.0f)
                denom += 1.0f / (dt * dt * config_.contact_stiffness);
            return denom > 1.0e-12f ? 1.0f / denom : 0.0f;
        };
        hp.normal_mass = eff_mass(c.normal);
        hp.t1_mass = eff_mass(c.tangent1);
        hp.t2_mass = eff_mass(c.tangent2);
        hp.mass_scale = soft.mass_scale;
        hp.impulse_scale = soft.impulse_scale;

        // Restitution + soft-contact position bias.
        const Vec3 rel_v = (b.velocity + b.angular_velocity.cross(hp.rb)) -
                           (a.velocity + a.angular_velocity.cross(hp.ra));
        const float vn = rel_v.dot(c.normal);
        float bias = 0.0f;
        if (soft.bias_rate > 0.0f) {
            bias += std::min(soft.bias_rate * std::max(cp.penetration - 0.002f, 0.0f),
                             config_.max_position_correction / std::max(dt, 1.0e-5f));
        }
        if (vn < -c.restitution_threshold && c.restitution > 0.0f) {
            bias = std::max(bias, -c.restitution * vn);
        }
        hp.bias = bias;

        // Warm-start matching from persistent cache (by feature_id first, then local proximity).
        if (cached) {
            int best_match = -1;
            float best_d2 = 0.04f; // 20cm matching radius
            for (int m = 0; m < cached->count; ++m) {
                if (cp.feature_id != 0 && cached->points[m].feature_id == cp.feature_id) {
                    best_match = m;
                    break;
                }
                const float d2 = (cached->points[m].position - cp.position).length_squared();
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best_match = m;
                }
            }
            if (best_match >= 0) {
                const auto &mp = cached->points[best_match];
                hp.normal_impulse = mp.normal_impulse;
                // Re-project cached world tangent impulse onto new (tangent1, tangent2) basis.
                const Vec3 old_t = cached->tangent1 * mp.t1_impulse + cached->tangent2 * mp.t2_impulse;
                hp.t1_impulse = old_t.dot(c.tangent1);
                hp.t2_impulse = old_t.dot(c.tangent2);
                ++step_statistics_.warm_started_points;
            }
        }

        step_statistics_.max_penetration = std::max(step_statistics_.max_penetration, cp.penetration);
        points_.push(hp, cold);
    }

    const std::size_t ci = constraints_.size();
    constraints_.push_back(c);
    if (c.active)
        active_constraints_.push_back(ci);
    else
        ++step_statistics_.sleeping_contacts;
}

void build_contacts(float dt, bool emit_events) {
    const auto det_start = detail_clock();
    contact_build_ran_ = true;
    ++step_statistics_.detection_passes;

    if (config_.enable_broadphase)
        sync_broadphase(false);

    constraints_.clear();
    active_constraints_.clear();
    points_.clear();

    std::vector<ContactKey> next_contacts;
    std::vector<std::uint64_t> next_triggers;

    const std::size_t n = bodies_.size();
    auto process_pair = [&](std::size_t ia, std::size_t ib) {
        Body &a = *bodies_[ia];
        Body &b = *bodies_[ib];
        const bool any_trigger = a.trigger || b.trigger || !a.use_default_shape || !b.use_default_shape;
        if (a.type != BodyType::Dynamic && b.type != BodyType::Dynamic && !any_trigger)
            return;
        if (a.sleeping && b.sleeping && !any_trigger)
            return;
        if (!joint_collision_allowed(&a, &b))
            return;

        if (config_.enable_broadphase && ia < body_bounds_.size() && ib < body_bounds_.size()) {
            if (!body_bounds_[ia].overlaps(body_bounds_[ib]))
                return;
        }

        auto test_shapes = [&](Fixture *fa, const Shape &sa, const Transform &ta,
                               std::uint32_t ga, std::uint32_t ma, bool trig_a,
                               Fixture *fb, const Shape &sb, const Transform &tb,
                               std::uint32_t gb, std::uint32_t mb, bool trig_b) {
            ++step_statistics_.fixture_pairs;
            if ((ma & gb) == 0 || (mb & ga) == 0)
                return;
            if (contact_filter && fa && fb && !contact_filter(*fa, *fb))
                return;
            ++step_statistics_.narrow_tests;
            const Manifold m = collide(sa, ta, sb, tb);
            if (m.count <= 0)
                return;

            if (trig_a || trig_b) {
                next_triggers.push_back(pair_key(ia, ib));
                return;
            }
            if (a.type != BodyType::Dynamic && b.type != BodyType::Dynamic)
                return;

            if (fa && fb) {
                next_contacts.push_back({
                    reinterpret_cast<std::uintptr_t>(&a),
                    reinterpret_cast<std::uintptr_t>(&b),
                    reinterpret_cast<std::uintptr_t>(fa),
                    reinterpret_cast<std::uintptr_t>(fb),
                });
            }
            assemble_constraint_from_manifold(ia, ib, fa, fb, m, dt);
        };

        if (a.use_default_shape && b.use_default_shape) {
            test_shapes(nullptr, a.shape, a.transform, a.collision_group, a.collision_mask, a.trigger,
                        nullptr, b.shape, b.transform, b.collision_group, b.collision_mask, b.trigger);
        } else if (a.use_default_shape) {
            for (const auto &fb : b.fixtures) {
                if (!fb) continue;
                test_shapes(nullptr, a.shape, a.transform, a.collision_group, a.collision_mask, a.trigger,
                            fb.get(), fb->shape, fixture_transform(*fb), fb->collision_group, fb->collision_mask, fb->trigger);
            }
        } else if (b.use_default_shape) {
            for (const auto &fa : a.fixtures) {
                if (!fa) continue;
                test_shapes(fa.get(), fa->shape, fixture_transform(*fa), fa->collision_group, fa->collision_mask, fa->trigger,
                            nullptr, b.shape, b.transform, b.collision_group, b.collision_mask, b.trigger);
            }
        } else {
            for (const auto &fa : a.fixtures) {
                if (!fa) continue;
                const Transform ta = fixture_transform(*fa);
                for (const auto &fb : b.fixtures) {
                    if (!fb) continue;
                    test_shapes(fa.get(), fa->shape, ta, fa->collision_group, fa->collision_mask, fa->trigger,
                                fb.get(), fb->shape, fixture_transform(*fb), fb->collision_group, fb->collision_mask, fb->trigger);
                }
            }
        }
    };

    if (config_.enable_broadphase) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j : neighbors_[i]) {
                if (j <= i) continue;
                ++step_statistics_.candidate_pairs;
                process_pair(i, j);
            }
        }
    } else {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                ++step_statistics_.candidate_pairs;
                process_pair(i, j);
            }
        }
    }

    if (emit_events) {
        // Trigger enter/exit transitions.
        std::sort(next_triggers.begin(), next_triggers.end());
        next_triggers.erase(std::unique(next_triggers.begin(), next_triggers.end()), next_triggers.end());
        if (on_trigger) {
            auto prev = std::move(active_triggers_);
            active_triggers_ = next_triggers;
            for (auto k : prev) {
                if (!std::binary_search(active_triggers_.begin(), active_triggers_.end(), k)) {
                    const auto [ia, ib] = unpack_key(k);
                    if (ia < bodies_.size() && ib < bodies_.size())
                        on_trigger(*bodies_[ia], *bodies_[ib], false);
                }
            }
            for (auto k : active_triggers_) {
                if (!std::binary_search(prev.begin(), prev.end(), k)) {
                    const auto [ia, ib] = unpack_key(k);
                    if (ia < bodies_.size() && ib < bodies_.size())
                        on_trigger(*bodies_[ia], *bodies_[ib], true);
                }
            }
        } else {
            active_triggers_ = std::move(next_triggers);
        }

        // Fixture contact begin/end transitions.
        std::sort(next_contacts.begin(), next_contacts.end());
        next_contacts.erase(std::unique(next_contacts.begin(), next_contacts.end()), next_contacts.end());
        if (on_contact) {
            auto prev = std::move(active_contacts_);
            active_contacts_ = next_contacts;
            for (const auto &k : prev) {
                if (!std::binary_search(active_contacts_.begin(), active_contacts_.end(), k)) {
                    on_contact(*reinterpret_cast<Fixture *>(k[2]), *reinterpret_cast<Fixture *>(k[3]), false);
                }
            }
            for (const auto &k : active_contacts_) {
                if (!std::binary_search(prev.begin(), prev.end(), k)) {
                    on_contact(*reinterpret_cast<Fixture *>(k[2]), *reinterpret_cast<Fixture *>(k[3]), true);
                }
            }
        } else {
            active_contacts_ = std::move(next_contacts);
        }
    }

    step_statistics_.constraints = constraints_.size();
    step_statistics_.active_constraints = active_constraints_.size();
    step_statistics_.cached_manifolds = contact_cache_.size();
    step_statistics_.detection_ms += milliseconds(det_start);
    built_body_count_ = bodies_.size();
    built_joint_count_ = joints_.size();
    built_dt_ = dt;
    built_with_filter_ = static_cast<bool>(contact_filter);
    contacts_stale_ = false;
    solver_islands_valid_ = false;
}

void save_constraints(float /*dt*/) {
    const auto t0 = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};
    for (const auto &c : constraints_) {
        CachedContact &cc = contact_cache_.upsert(c.key);
        cc.normal = c.normal;
        cc.tangent1 = c.tangent1;
        cc.tangent2 = c.tangent2;
        cc.count = c.count;
        cc.last_epoch = motion_epoch_;
        for (int k = 0; k < c.count; ++k) {
            const auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
            const auto &cp = points_.cold[c.point_begin + static_cast<std::size_t>(k)];
            cc.points[k] = {cp.world_point, cp.local_a, cp.local_b, cp.feature_id,
                            hp.normal_impulse, hp.t1_impulse, hp.t2_impulse};
        }
    }
    contact_cache_.prune_stale(motion_epoch_, 2);
    if (config_.detailed_profiling)
        step_statistics_.save_ms += milliseconds(t0);
}

void dispatch_post_solve() {
    if (!on_post_solve)
        return;
    for (std::size_t ci : active_constraints_) {
        const auto &c = constraints_[ci];
        float n_sum = 0.0f;
        float t_sum = 0.0f;
        for (int k = 0; k < c.count; ++k) {
            const auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
            n_sum += hp.normal_impulse;
            t_sum += std::sqrt(hp.t1_impulse * hp.t1_impulse + hp.t2_impulse * hp.t2_impulse);
        }
        PostSolveContact ev{};
        ev.body_a = c.a;
        ev.body_b = c.b;
        ev.fixture_a = c.fixture_a;
        ev.fixture_b = c.fixture_b;
        ev.normal = c.normal;
        ev.normal_impulse = n_sum;
        ev.tangent_impulse = t_sum;
        on_post_solve(ev);
    }
}

#endif
