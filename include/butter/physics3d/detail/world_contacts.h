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

void set_point_coefficients(const Constraint &c, ContactPointHot &hp, float penetration, float dt,
                            ContactSoftness soft, const Mat3 &inv_ia, const Mat3 &inv_ib,
                            float ima, float imb) {
    const Body &a = *c.a, &b = *c.b;
    auto eff_mass = [&](const Vec3 &dir) -> float {
        const Vec3 ra_d = hp.ra.cross(dir);
        const Vec3 rb_d = hp.rb.cross(dir);
        float denom = a.directional_mass(dir, ima) + b.directional_mass(dir, imb)
                    + ra_d.dot(inv_ia * ra_d) + rb_d.dot(inv_ib * rb_d);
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
        bias += std::min(soft.bias_rate * std::max(penetration - 0.002f, 0.0f),
                         config_.max_position_correction / std::max(dt, 1.0e-5f));
    }
    if (vn < -c.restitution_threshold && c.restitution > 0.0f) {
        bias = std::max(bias, -c.restitution * vn);
    }
    hp.bias = penetration < 0 && bias == 0 ? penetration / dt : bias;
}

void refresh_contacts(std::span<const std::size_t> indices, float dt) {
    const ContactSoftness soft = ContactSoftness::make(config_.contact_hertz, config_.contact_damping_ratio, dt);
    for (const auto ci : indices) {
        Constraint &c = constraints_[ci];
        const float step_ratio = c.impulse_dt > 0 ? dt / c.impulse_dt : 1.0f;
        c.impulse_dt = dt;
        const Body &a = *c.a, &b = *c.b;
        const Mat3 ia = cached_inverse_inertia(a), ib = cached_inverse_inertia(b);
        const Vec3 com_a = a.center_of_mass(), com_b = b.center_of_mass();
        for (int k = 0; k < c.count; ++k) {
            auto &cold = points_.cold[c.point_begin + k];
            auto &hot = points_.hot[c.point_begin + k];
            hot.normal_impulse *= step_ratio;
            hot.t1_impulse *= step_ratio;
            hot.t2_impulse *= step_ratio;
            const Vec3 wa = transform_point(a.transform, cold.local_a);
            const Vec3 wb = transform_point(b.transform, cold.local_b);
            cold.world_point = (wa + wb) * 0.5f;
            hot.ra = cold.world_point - com_a;
            hot.rb = cold.world_point - com_b;
            const float penetration = cold.penetration - (wb - wa).dot(c.normal);
            set_point_coefficients(c, hot, penetration, dt, soft, ia, ib,
                                   a.is_dynamic() ? a.inverse_mass : 0, b.is_dynamic() ? b.inverse_mass : 0);
            // A separated cached point may let the bodies approach until they close the gap.

        }
    }
    ++step_statistics_.refreshed_contact_steps;
}

void assemble_constraint_from_manifold(std::size_t ia, std::size_t ib,
                                       Fixture *fa, Fixture *fb,
                                       const Manifold &manifold, float dt,
                                       const ContactKey &key, const CachedContact *cached) {
    Body &a = *bodies_[ia];
    Body &b = *bodies_[ib];
    const Material &ma = fa ? fa->material : a.material;
    const Material &mb = fb ? fb->material : b.material;
    const float rest_thresh = std::min(fa ? fa->restitution_threshold : 1.0f,
                                       fb ? fb->restitution_threshold : 1.0f);

    float friction = Material::combine_friction(ma, mb);
    float restitution = Material::combine_restitution(ma, mb);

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

    Constraint c{};
    c.impulse_dt = dt;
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
    {
        const Shape &sa = fa ? fa->shape : a.shape;
        const Shape &sb = fb ? fb->shape : b.shape;
        const bool zero_off = a.local_center == Vec3{} && b.local_center == Vec3{} &&
                              (!fa || fa->local.position == Vec3{}) &&
                              (!fb || fb->local.position == Vec3{});
        c.sphere_sphere = zero_off && manifold.count == 1 &&
                          std::holds_alternative<Sphere>(sa) && std::holds_alternative<Sphere>(sb);
    }

    const ContactSoftness soft = ContactSoftness::make(config_.contact_hertz, config_.contact_damping_ratio, dt);
    const Vec3 com_a = a.center_of_mass();
    const Vec3 com_b = b.center_of_mass();
    const Mat3 inv_ia = cached_inverse_inertia(a);
    const Mat3 inv_ib = cached_inverse_inertia(b);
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

        set_point_coefficients(c, hp, cp.penetration, dt, soft, inv_ia, inv_ib, ima, imb);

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
                const float ratio = cached->impulse_dt > 0 ? dt / cached->impulse_dt : 1.0f;
                hp.normal_impulse = ratio * mp.normal_impulse;
                // Re-project cached world tangent impulse onto new (tangent1, tangent2) basis.
                const Vec3 old_t = cached->tangent1 * mp.t1_impulse + cached->tangent2 * mp.t2_impulse;
                hp.t1_impulse = ratio * old_t.dot(c.tangent1);
                hp.t2_impulse = ratio * old_t.dot(c.tangent2);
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

std::vector<ContactKey> next_contact_keys_;
std::vector<std::uint64_t> next_trigger_keys_;

struct ContactBodyStamp {
    Transform pose{};
    std::uint64_t properties{};
};
std::vector<ContactBodyStamp> contact_body_stamps_;
bool contact_stamps_valid_{};
float detected_margin_{};

// Direct property writes remain observable even when no fixtures enter or leave
// the broad phase. Velocity, mass and inertia only affect refreshed coefficients.
std::uint64_t contact_properties(std::size_t slot) const {
    const Body &b = *bodies_[slot];
    auto h = config_.enable_broadphase ? sync_geom_hash_[slot] : body_geometry_hash(b);
    h = hash_combine_u64(h, static_cast<unsigned>(b.type));
    h = hash_combine_u64(h, b.is_dynamic());
    h = hash_combine_u64(h, b.sleeping);
    auto fixture_properties = [&](const auto &f) {
        h = hash_combine_u64(h, f.collision_group);
        h = hash_combine_u64(h, f.collision_mask);
        h = hash_combine_u64(h, f.trigger);
        h = hash_float(h, f.material.friction);
        h = hash_float(h, f.material.restitution);
    };
    if (b.use_default_shape) fixture_properties(b);
    else for (const auto &f : b.fixtures) {
        if (!f) continue;
        fixture_properties(*f);
        h = hash_float(h, f->restitution_threshold);
    }
    return h;
}

// A TOI may leave the surfaces a small distance apart. Retain signed
// separation so these resting pairs can carry load on the next discrete solve.
static Manifold solver_manifold(const Shape &a, const Transform &ta, const Shape &b, const Transform &tb,
                                float margin) {
    if (const auto *box_a = std::get_if<Box>(&a))
        if (const auto *box_b = std::get_if<Box>(&b))
            return detail::collide_box_box(*box_a, ta, *box_b, tb, margin);
    Manifold m = collide(a, ta, b, tb);
    if (m.count || margin <= 0 || triangle_surface(a) || triangle_surface(b))
        return m;
    const DistanceResult gap = gjk_distance(a, ta, b, tb);
    if (gap.distance > margin) return m;
    Vec3 normal = gap.normal;
    if (gap.overlapping) {
        const Vec3 axis = tb.position - ta.position;
        if (axis.length_squared() <= 1.0e-12f) return m;
        normal = axis.normalized();
    }
    const Vec3 offset = normal * (gap.distance + 1.0e-4f);
    Transform shifted = ta;
    shifted.position += offset;
    m = collide(a, shifted, b, tb);
    for (int i = 0; i < m.count; ++i) {
        m.points[i].position -= offset * 0.5f;
        m.points[i].penetration -= offset.dot(m.normal);
    }
    return m;
}

void build_contacts(float dt, bool emit_events, bool reuse_topology = true) {
    const auto det_start = detail_clock();
    contact_build_ran_ = true;
    if (config_.enable_broadphase)
        sync_broadphase(false);

    const float margin = std::max(1.0e-4f, config_.ccd.tolerance);
    const bool reusable = config_.incremental_contacts && !on_pre_solve && !contact_filter && !on_trigger && !on_contact;
    bool unchanged = reuse_topology && margin == detected_margin_ && reusable && contact_stamps_valid_ && !contacts_stale_ && !joint_filter_changed_ &&
                     contact_body_stamps_.size() == bodies_.size();
    // With no broad-phase edges the contact set is known. Avoid hashing
    // every material and pose, but keep the normal event/exit bookkeeping.
    // Invalidate the old stamps so the first returning edge must be tested.
    const bool empty_graph = config_.enable_broadphase && broadphase_candidate_count_ == 0;
    if (empty_graph) {
        unchanged = false;
    } else if (reusable) {
        const bool sparse_stamps = (!config_.track_direct_field_writes || edit_registry_covers_sync_) &&
                                   nonstatic_slots_valid_ && contact_stamps_valid_ &&
                                   contact_body_stamps_.size() == bodies_.size();
        contact_body_stamps_.resize(bodies_.size());
        if (sparse_stamps) {
            auto check_slot = [&](std::size_t i) {
                const auto hash = contact_properties(i);
                auto &stamp = contact_body_stamps_[i];
                unchanged = unchanged && same_transform(stamp.pose, bodies_[i]->transform) && stamp.properties == hash;
                stamp = {bodies_[i]->transform, hash};
            };
            for (std::size_t i : nonstatic_slots_) check_slot(i);
            if (!config_.track_direct_field_writes && external_mutations_) {
                for (std::uint32_t s : external_mutations_->slots)
                    if (s < bodies_.size() && bodies_[s]->is_static())
                        check_slot(s);
            } else if (config_.track_direct_field_writes) {
                for (std::size_t s : dirty_bodies_)
                    if (s < bodies_.size() && bodies_[s]->is_static())
                        check_slot(s);
            }
        } else {
            for (std::size_t i = 0; i < bodies_.size(); ++i) {
                const auto hash = contact_properties(i);
                auto &stamp = contact_body_stamps_[i];
                unchanged = unchanged && same_transform(stamp.pose, bodies_[i]->transform) && stamp.properties == hash;
                stamp = {bodies_[i]->transform, hash};
            }
        }
    }
    contact_stamps_valid_ = reusable && !empty_graph;
    detected_margin_ = margin;
    if (unchanged) {
        refresh_contacts(active_constraints_, dt);
        step_statistics_.constraints = constraints_.size();
        step_statistics_.active_constraints = active_constraints_.size();
        step_statistics_.cached_manifolds = contact_cache_.size();
        step_statistics_.reused_manifolds += constraints_.size();
        ++step_statistics_.unchanged_contact_steps;
        built_dt_ = dt;
        step_statistics_.detection_ms += milliseconds(det_start);
        return;
    }
    ++step_statistics_.detection_passes;
    constraints_.clear();
    active_constraints_.clear();
    points_.clear();

    auto &next_contacts = next_contact_keys_;
    auto &next_triggers = next_trigger_keys_;
    next_contacts.clear();
    next_triggers.clear();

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
            if (!body_bounds_[ia].expanded(margin).overlaps(body_bounds_[ib]))
                return;
        }

        auto test_shapes = [&](Fixture *fa, const Shape &sa, const Transform &ta,
                               std::uint32_t ga, std::uint32_t ma, bool trig_a,
                               Fixture *fb, const Shape &sb, const Transform &tb,
                               std::uint32_t gb, std::uint32_t mb, bool trig_b) {
            ++step_statistics_.fixture_pairs;
            if ((ma & gb) == 0 || (mb & ga) == 0)
                return;
            if (contact_filter) {
                Fixture view_a, view_b;
                const Fixture *efa = fa;
                const Fixture *efb = fb;
                if (!efa) {
                    view_a.body = &a;
                    view_a.collision_group = ga;
                    view_a.collision_mask = ma;
                    view_a.trigger = trig_a;
                    efa = &view_a;
                }
                if (!efb) {
                    view_b.body = &b;
                    view_b.collision_group = gb;
                    view_b.collision_mask = mb;
                    view_b.trigger = trig_b;
                    efb = &view_b;
                }
                if (!contact_filter(*efa, *efb))
                    return;
            }
            // AABB corners can overlap even when the spheres have a
            // positive gap. Cull these pairs before cache lookup and GJK,
            // retaining the speculative band and its existing warm start.
            if (const auto *sphere_a = std::get_if<Sphere>(&sa)) {
                if (const auto *sphere_b = std::get_if<Sphere>(&sb)) {
                    const float reach = sphere_a->radius + sphere_b->radius + margin;
                    if ((tb.position - ta.position).length_squared() > reach * reach) return;
                }
            }
            const ContactKey key{reinterpret_cast<std::uintptr_t>(&a), reinterpret_cast<std::uintptr_t>(&b),
                                 reinterpret_cast<std::uintptr_t>(fa), reinterpret_cast<std::uintptr_t>(fb)};
            const bool cache_geometry = config_.incremental_contacts && !trig_a && !trig_b;
            auto *cached = cache_geometry ? contact_cache_.find(key) : nullptr;
            const auto geometry = [&](std::size_t slot) {
                return config_.enable_broadphase ? sync_geom_hash_[slot] : body_geometry_hash(*bodies_[slot]);
            };
            Manifold m{};
            if (cached && cached->detected.count > 0 &&
                cached->detected_margin == margin && cached->geometry_a == geometry(ia) && cached->geometry_b == geometry(ib) &&
                same_quat(ta.rotation, cached->detected_a.rotation) &&
                same_quat(tb.rotation, cached->detected_b.rotation) &&
                ta.position - cached->detected_a.position == tb.position - cached->detected_b.position) {
                m = cached->detected;
                const Vec3 shift = ta.position - cached->detected_a.position;
                for (int i = 0; i < m.count; ++i) m.points[i].position += shift;
                ++step_statistics_.reused_manifolds;
                if (shift != Vec3{}) ++step_statistics_.translated_manifolds;
            } else {
                ++step_statistics_.narrow_tests;
                m = solver_manifold(sa, ta, sb, tb, trig_a || trig_b ? 0.0f : margin);
                if (cache_geometry && m.count > 0) {
                    if (!cached) cached = &contact_cache_.upsert(key);
                    auto &entry = *cached;
                    entry.detected = m;
                    entry.detected_margin = margin;
                    entry.detected_a = ta;
                    entry.detected_b = tb;
                    entry.geometry_a = geometry(ia);
                    entry.geometry_b = geometry(ib);
                }
            }
            if (m.count <= 0)
                return;

            if (trig_a || trig_b) {
                if (trig_a) next_triggers.push_back(trigger_key(ia, ib));
                if (trig_b) next_triggers.push_back(trigger_key(ib, ia));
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
            // Even without manifold reuse, the impulse cache still applies.
            if (!cache_geometry) cached = contact_cache_.find(key);
            assemble_constraint_from_manifold(ia, ib, fa, fb, m, dt, key, cached);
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
        if (!empty_graph && nonstatic_slots_valid_ && static_trigger_count_ == 0 &&
            nonstatic_slots_.size() * 4 < n) {
            sparse_pairs_.clear();
            for (std::size_t i : nonstatic_slots_) {
                if (i >= neighbors_.size()) continue;
                for (std::size_t j : neighbors_[i]) {
                    if (!bodies_[j]->is_static() && j <= i)
                        continue;
                    sparse_pairs_.emplace_back(std::min(i, j), std::max(i, j));
                }
            }
            std::sort(sparse_pairs_.begin(), sparse_pairs_.end());
            for (const auto &[ia, ib] : sparse_pairs_) {
                ++step_statistics_.candidate_pairs;
                process_pair(ia, ib);
            }
        } else {
            for (std::size_t i = 0; !empty_graph && i < n; ++i) {
                for (std::size_t j : neighbors_[i]) {
                    if (j <= i) continue;
                    ++step_statistics_.candidate_pairs;
                    process_pair(i, j);
                }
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
            active_triggers_.swap(next_triggers);
            const auto &prev = next_triggers;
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
            active_triggers_.swap(next_triggers);
        }

        // Fixture contact begin/end transitions.
        std::sort(next_contacts.begin(), next_contacts.end());
        next_contacts.erase(std::unique(next_contacts.begin(), next_contacts.end()), next_contacts.end());
        if (on_contact) {
            active_contacts_.swap(next_contacts);
            const auto &prev = next_contacts;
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
            active_contacts_.swap(next_contacts);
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
        cc.impulse_dt = c.impulse_dt;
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
