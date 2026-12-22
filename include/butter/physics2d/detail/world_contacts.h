#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    struct CallbackLock {
        bool &flag;
        bool previous;
        explicit CallbackLock(bool &value) : flag(value), previous(value) { flag = true; }
        ~CallbackLock() { flag = previous; }
    };
    bool locked_{false};
    std::vector<std::pair<Fixture *, Fixture *>> active_contacts_;
    std::vector<std::pair<Fixture *, Fixture *>> current_contacts_;
    std::vector<std::uint64_t> current_triggers_;
    bool insert_active_contact(const std::pair<Fixture *, Fixture *> &key) {
        auto it = std::lower_bound(active_contacts_.begin(), active_contacts_.end(), key);
        if (it != active_contacts_.end() && *it == key)
            return false;
        active_contacts_.insert(it, key);
        return true;
    }
    bool insert_active_trigger(std::uint64_t key) {
        auto it = std::lower_bound(active_triggers_.begin(), active_triggers_.end(), key);
        if (it != active_triggers_.end() && *it == key)
            return false;
        active_triggers_.insert(it, key);
        return true;
    }
    void require_unlocked() const {
        if (locked_)
            throw std::logic_error("Cannot mutate a stepping physics world");
    }
    // Remove every constraint `drop` accepts, rebuilding the flat point array
    // around the survivors. A surviving constraint keeps its identity, its
    // manifold, its friction and -- because the accumulated impulses live in the
    // points -- its warm-start state, so a scene that is not touching the
    // destroyed body keeps solving from where it was instead of starting from
    // zero. The solve order is preserved, which is what keeps the trajectories
    // of the surviving contacts comparable.
    template <class Drop> void drop_constraints_for(Drop &&drop) {
        if (std::none_of(constraints_.begin(), constraints_.end(), drop))
            return;
        ContactPoints kept;
        kept.reserve(points_.size());
        std::size_t write = 0;
        for (Constraint &c : constraints_) {
            if (drop(c))
                continue;
            const int begin = int(kept.size());
            for (int k = 0; k < c.count; ++k) {
                const auto p = points_.at(std::size_t(c.point_begin + k));
                kept.push(ConstraintPoint{p.local_a, p.local_b, p.normal_impulse, p.tangent_impulse,
                                          p.target, p.feature});
            }
            c.point_begin = begin;
            constraints_[write++] = c;
        }
        constraints_.resize(write);
        points_ = std::move(kept);
        points_live_ = points_.size();
        active_constraints_.clear();
        for (std::size_t i = 0; i < constraints_.size(); ++i)
            if (constraints_[i].a->is_dynamic() || constraints_[i].b->is_dynamic())
                active_constraints_.push_back(i);
        solid_contacts_.clear();
        for (const Constraint &c : constraints_)
            if (!config_.single_detect && c.event_contact && !c.default_a && !c.default_b)
                solid_contacts_.push_back(c.key);
        if (solid_contacts_.size() > 1) std::sort(solid_contacts_.begin(), solid_contacts_.end());
        velocity_geometry_.clear();
    }
    // Move the last slot's entry into `index` and drop it. Every per-slot view
    // of a body has to go through this when a slot is reused, or that slot would
    // keep the destroyed body's snapshot and report the survivor as edited.
    template <class T>
    static void move_slot(std::vector<T> &values, std::size_t index, std::size_t last) {
        if (values.size() <= last)
            return;
        if (index != last)
            values[index] = std::move(values[last]);
        values.pop_back();
    }
    // Give the per-slot views an entry for a newly appended slot. Only valid
    // while the broad-phase index is up to date, which the caller checks.
    void grow_slots(std::size_t count) {
        body_first_proxy_.resize(count, kNoFixture);
        body_bounds_.resize(count, AABB{});
        body_radius_.resize(count, -1.0f);
        sync_transform_.resize(count);
        sync_type_.resize(count);
        sync_hash_.resize(count, 0);
        sync_default_.resize(count, 0);
        sync_sleeping_.resize(count, 0);
        sync_fixtures_.resize(count);
        edit_states_.resize(count);
        edit_fixtures_.resize(count);
        dirty_stamp_.resize(count, 0);
        neighbors_.resize(count);
        fat_neighbors_.resize(count);
        pair_stamp_.resize(count, 0);
        member_stamp_.resize(count, 0);
        query_stamp_.resize(count, 0);
    }
    // `values[i]`, or nullptr when that view has not been built yet. A body can
    // be destroyed before the broad phase has ever been synced -- a world that
    // builds a scene and immediately drops something out of it -- and then there
    // are no per-slot views to move. The next sync builds them from the bodies
    // that are still there.
    template <class T> static const T *at_or_null(const std::vector<T> &values, std::size_t i) {
        return i < values.size() ? &values[i] : nullptr;
    }
    static const std::vector<std::size_t> &
    list_or_empty(const std::vector<std::vector<std::size_t>> &values, std::size_t i) {
        static const std::vector<std::size_t> empty;
        return i < values.size() ? values[i] : empty;
    }
    // Take one body's proxies out of the tree. The tree's node ids come from a
    // free list, so destroying one body's proxies leaves every other proxy's id
    // valid: nothing else has to be touched.
    void drop_body_proxies(std::size_t index) const {
        if (index >= body_first_proxy_.size())
            return;
        for (std::uint32_t p = body_first_proxy_[index]; p != kNoFixture; p = proxies_[p].next)
            tree_.destroy_proxy(proxies_[p].node);
        body_first_proxy_[index] = kNoFixture;
        if (index < body_bounds_.size())
            body_bounds_[index] = AABB{};
        if (index < body_radius_.size())
            body_radius_[index] = -1.0f;
    }
    // Take one body's obstacle proxies out of the obstacle tree. Same shape as
    // `drop_body_proxies`: the tree's node ids come from a free list, so only
    // this body's proxies have to be removed and nothing else moves.
    void drop_obstacle_proxies(std::size_t index) const {
        if (index >= obstacle_first_proxy_.size())
            return;
        for (std::uint32_t p = obstacle_first_proxy_[index]; p != kNoFixture;
             p = obstacle_proxies_[p].next)
            obstacle_tree_.destroy_proxy(obstacle_proxies_[p].node);
        obstacle_first_proxy_[index] = kNoFixture;
    }
    // Both proxy stores keep dead entries for destroyed bodies, because the
    // entries of every other body are addressed by index and renumbering them
    // would cost exactly the full rebuild this is here to avoid. Compact once the
    // dead ones outnumber the live ones: the rebuild is paid for by the churn
    // that created them, so the amortised cost of a destroy stays constant.
    void compact_proxies_if_needed() {
        if (proxies_.size() > 2 * bodies_.size() + 64)
            broadphase_dirty_ = true;
        if (obstacle_proxies_.size() > 2 * bodies_.size() + 64)
            obstacle_types_.clear(); // Forces sync_obstacles to rebuild the index.
    }
    // Re-file one body against its current fixture set, locally: only this
    // body's proxies are destroyed and recreated, and only its own candidate
    // list is re-derived. Used when a fixture is added to or removed from a body
    // that is already in the index.
    void reindex_body(Body &body) {
        ccd_pending_edits_.mark(body.slot);
        ccd_static_edited_ |= body.type == BodyType::Static;
        if (broadphase_dirty_ || body_first_proxy_.size() != bodies_.size())
            return; // Nothing filed yet: the next sync builds it from the fixtures.
        const std::size_t index = body.slot;
        const float margin = fat_margin();
        drop_body_proxies(index);
        create_body_proxies(index, margin);
        if (config_.enable_broadphase)
            refresh_fat_neighbors(index);
        refresh_pairs(index, margin);
        if (body.type != BodyType::Dynamic)
            obstacle_dirty_slots_.push_back(index);
        if (external_mutations_)
            external_mutations_->mark(std::uint32_t(index));
    }
    void forget_contacts(Fixture *fixture) {
        CallbackLock lock(locked_);
        std::size_t write = 0;
        for (std::size_t r = 0; r < active_contacts_.size(); ++r) {
            const auto pair = active_contacts_[r];
            if (pair.first == fixture || pair.second == fixture) {
                if (on_contact)
                    on_contact(*pair.first, *pair.second, false);
            } else {
                active_contacts_[write++] = pair;
            }
        }
        active_contacts_.resize(write);
    }
    static Fixture legacy_fixture(Body &b) {
        Fixture f;
        f.body = &b;
        f.shape = b.shape;
        f.material = b.material;
        f.trigger = b.trigger;
        f.collision_group = b.collision_group;
        f.collision_mask = b.collision_mask;
        f.restitution_threshold = 0;
        return f;
    }
    struct FixtureView {
        Body *body{};
        Fixture *fixture{}; // nullptr for legacy default-shape body
        const Shape *shape{};
        Transform local{};
        Material material{};
        float restitution_threshold{};
        std::uint32_t collision_group{1};
        std::uint32_t collision_mask{0xffffffffu};
        bool trigger{false};
        static FixtureView from_body(Body &b) {
            return {&b, nullptr, &b.shape, {}, b.material, 0.0f,
                    b.collision_group, b.collision_mask, b.trigger};
        }
        static FixtureView from_fixture(Fixture &f) {
            return {f.body, &f, &f.shape, f.local, f.material, f.restitution_threshold,
                    f.collision_group, f.collision_mask, f.trigger};
        }
    };
    static Transform fixture_transform_view(const FixtureView &v) {
        const auto &t = v.body->transform;
        if (!v.fixture || (v.local.position.x == 0 && v.local.position.y == 0))
            return {t.position, t.angle + v.local.angle};
        return {t.position + rotate(v.local.position, Rot(t.angle)), t.angle + v.local.angle};
    }
    // Zero-copy pair visitor: avoids copying Shape variants (and heap-allocated
    // Polygon/Mesh outlines) into temporary Fixture objects for default-shape bodies.
    template <class F> static void visit_pair_views(Body &a, Body &b, F &&fn) {
        if (a.use_default_shape && b.use_default_shape) {
            const FixtureView fa = FixtureView::from_body(a), fb = FixtureView::from_body(b);
            fn(fa, fb);
        } else if (a.use_default_shape) {
            const FixtureView fa = FixtureView::from_body(a);
            for (auto &y : b.fixtures)
                fn(fa, FixtureView::from_fixture(*y));
        } else if (b.use_default_shape) {
            const FixtureView fb = FixtureView::from_body(b);
            for (auto &x : a.fixtures)
                fn(FixtureView::from_fixture(*x), fb);
        } else {
            for (auto &x : a.fixtures) {
                const FixtureView fa = FixtureView::from_fixture(*x);
                for (auto &y : b.fixtures)
                    fn(fa, FixtureView::from_fixture(*y));
            }
        }
    }
    bool allowed(const Fixture &a, const Fixture &b) const {
        if (!(a.collision_group & b.collision_mask) || !(b.collision_group & a.collision_mask))
            return false;
        if (!joint_collision_allowed(a.body, b.body))
            return false;
        return !contact_filter || contact_filter(a, b);
    }
    bool allowed(const FixtureView &a, const FixtureView &b) const {
        if (!(a.collision_group & b.collision_mask) || !(b.collision_group & a.collision_mask))
            return false;
        if (!joint_collision_allowed(a.body, b.body))
            return false;
        if (!contact_filter)
            return true;
        Fixture legacy_a{}, legacy_b{};
        const Fixture *fa = a.fixture;
        const Fixture *fb = b.fixture;
        if (!fa) {
            legacy_a = legacy_fixture(*a.body);
            fa = &legacy_a;
        }
        if (!fb) {
            legacy_b = legacy_fixture(*b.body);
            fb = &legacy_b;
        }
        return contact_filter(*fa, *fb);
    }
    static AABB body_aabb(const Body &b) {
        if (b.use_default_shape)
            return compute_aabb(b.shape, b.transform);
        if (b.fixtures.empty())
            return {b.transform.position, b.transform.position};
        AABB result =
            compute_aabb(b.fixtures.front()->shape, fixture_transform(*b.fixtures.front()));
        for (const auto &f : b.fixtures) {
            auto bounds = compute_aabb(f->shape, fixture_transform(*f));
            result.min.x = std::min(result.min.x, bounds.min.x);
            result.min.y = std::min(result.min.y, bounds.min.y);
            result.max.x = std::max(result.max.x, bounds.max.x);
            result.max.y = std::max(result.max.y, bounds.max.y);
        }
        return result;
    }
    using Clock = std::chrono::steady_clock;
    static double milliseconds(Clock::time_point start) {
        if (start == Clock::time_point{})
            return 0;
        return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    }
    Clock::time_point detail_clock() const {
        return config_.detailed_profiling ? Clock::now() : Clock::time_point{};
    }
    // Contact assembly and both solver passes are serial when they read
    // rotations. The angle itself is the key, including after a joint moves
    // a body, a projection is clamped, or a dense body slot is reused.
    struct ContactRotation { float angle{}; Rot rotation{}; };
    std::vector<ContactRotation> contact_rotations_;
    Rot contact_rotation(const Body &body) {
        auto &entry = contact_rotations_[body.slot];
        if (entry.angle != body.transform.angle) {
            entry.angle = body.transform.angle;
            entry.rotation = Rot(entry.angle);
        }
        return entry.rotation;
    }
    using ConstraintPoint = detail::ConstraintPoint;
    using ContactKey = detail::ContactKey;
    using ContactPoints = detail::ContactPoints;
    using Constraint = detail::Constraint;
    using CachedContact = detail::CachedContact;
    using FlatContactCache = detail::FlatContactCache;
    std::size_t cache_generation_{};
    FlatContactCache contact_cache_;
    std::vector<std::vector<std::size_t>> pair_hints_;
    std::size_t persistent_count_{};
    std::vector<Constraint> constraints_;
    ContactPoints points_;
    std::vector<std::size_t> active_constraints_;
    // Set when this step actually rebuilt the contact set. When it did not, the
    // contacts, the event state and the persistent cache are all still the ones
    // the previous step left behind.
    bool contact_build_ran_{false};
    // Set by `assemble_pair` when an existing constraint cannot express the new
    // state without the constraint array growing or shrinking -- the pair
    // separated, the manifold vanished, or its event membership flipped. The
    // in-place refresh abandons itself and falls back to a full rebuild, which
    // is the only path that can move the array.
    bool refresh_conflict_{false};
    // Scratch for the in-place contact refresh: which bodies moved this build,
    // which candidate pairs touch them, and how many contact points are live in
    // `points_` (the rest of that store is the waste a narrow manifold leaves
    // behind, and the refresh defers to a rebuild once it is worth reclaiming).
    std::vector<std::uint32_t> refresh_stamp_;
    std::uint32_t refresh_stamp_value_{0};
    std::vector<std::size_t> moved_bodies_;
    std::vector<std::pair<std::size_t, std::size_t>> affected_pairs_;
    std::size_t points_live_{0};
    struct VelocityGeometry {
        Vec2 ra[2], rb[2], normal{}, tangent{};
        float normal_mass[2]{}, normal_inv[2]{}, tangent_inv[2]{};
        float k01{}, determinant{}, inv_determinant{};
        float bias[2]{};
        float inv_mass_a{}, inv_inertia_a{}, inv_mass_b{}, inv_inertia_b{};
        float friction{};
        std::uint32_t slot_a{}, slot_b{};
        int point_begin{}, count{};
        bool movable{};
        bool circle_circle{};
        float circle_arm_a{}, circle_arm_b{};
        Body *a{}, *b{};
    };
    std::vector<VelocityGeometry> velocity_geometry_;
    std::vector<ContactKey> solid_contacts_;
    mutable StepStatistics step_statistics_{};
    double simulation_time_{};
    static float inv_mass(const Body &b) { return b.is_dynamic() ? b.inverse_mass : 0; }
    static float inv_inertia(const Body &b) {
        return b.is_dynamic() && !b.fixed_rotation ? b.inverse_inertia : 0;
    }
    // World point to a body-local offset from its origin (what anchors store).
    static Vec2 to_local(const Body &body, Vec2 world_point) {
        return rotate(world_point - body.transform.position, inverse(Rot(body.transform.angle)));
    }
    static Vec2 point_velocity(const Body &b, Vec2 r) {
        if (b.type == BodyType::Static || b.sleeping)
            return {};
        return b.velocity + Vec2{-b.angular_velocity * r.y, b.angular_velocity * r.x};
    }
    static void apply(Constraint &c, Vec2 ra, Vec2 rb, Vec2 impulse) {
        c.a->velocity -= impulse * inv_mass(*c.a);
        c.b->velocity += impulse * inv_mass(*c.b);
        c.a->angular_velocity -= ra.cross(impulse) * inv_inertia(*c.a);
        c.b->angular_velocity += rb.cross(impulse) * inv_inertia(*c.b);
    }
    void save_constraints(float dt) {
        auto start = detail_clock();
        if (!config_.single_detect) ++cache_generation_;
        for (auto &c : constraints_) {
            auto &cached = contact_cache_.acquire(c.key, c.cache_slot);
            cached.transform_a = c.a->transform;
            cached.transform_b = c.b->transform;
            if (config_.single_detect) {
                // Geometry stays in the broad-phase pair until its next
                // detection. Only the two solved impulses changed in the pass.
                for (int k = 0; k < c.count; ++k) {
                    const auto &hot = points_.hot[c.point_begin + k];
                    cached.points[k].normal_impulse = hot.normal_impulse;
                    cached.points[k].tangent_impulse = hot.tangent_impulse;
                }
            } else {
                cached.c = c;
                cached.dt = dt;
                cached.generation = cache_generation_;
                cached.shape_hash_a = c.shape_hash_a;
                cached.shape_hash_b = c.shape_hash_b;
                for (int k = 0; k < c.count; ++k)
                    cached.points[k] = points_.value(std::size_t(c.point_begin + k));
            }
        }
        if (!config_.single_detect) contact_cache_.erase_if([&](const ContactKey &, const CachedContact &item) {
            return item.generation != cache_generation_;
        });
        step_statistics_.cache_ms += milliseconds(start);
    }
    static ContactKey contact_key(const Fixture &a, const Fixture &b) {
        return {reinterpret_cast<std::uintptr_t>(a.body), reinterpret_cast<std::uintptr_t>(b.body),
                a.body->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&a),
                b.body->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&b)};
    }
    static ContactKey contact_key(const FixtureView &a, const FixtureView &b) {
        return {reinterpret_cast<std::uintptr_t>(a.body), reinterpret_cast<std::uintptr_t>(b.body),
                reinterpret_cast<std::uintptr_t>(a.fixture),
                reinterpret_cast<std::uintptr_t>(b.fixture)};
    }
    static bool same_transform(const Transform &a, const Transform &b) {
        return a.position == b.position && a.angle == b.angle;
    }
    // -----------------------------------------------------------------------
    // Per-step shape hash memo
    //
    // A shape that takes part in many contacts used to be re-hashed for every
    // one of them, several times per step. The hash is now computed at most once
    // per shape per step: the memo lives on the shape's owner and is keyed by a
    // step epoch, so a direct write to the outline is still noticed (the hash is
    // recomputed on the next step) while a big shared floor costs one hash.
    // -----------------------------------------------------------------------
    mutable std::uint32_t hash_epoch_{1};
    static std::uint64_t memo_hash(const Shape &shape, std::uint64_t &cache,
                                   std::uint32_t &epoch, std::uint32_t current) {
        if (epoch != current) {
            cache = shape_hash(shape);
            epoch = current;
        }
        return cache;
    }
    std::uint64_t body_hash(const Body &body) const {
        return memo_hash(body.shape, body.shape_hash_cache, body.shape_hash_epoch, hash_epoch_);
    }
    std::uint64_t fixture_hash(const Fixture &fixture) const {
        return memo_hash(fixture.shape, fixture.shape_hash_cache, fixture.shape_hash_epoch,
                         hash_epoch_);
    }
    // -----------------------------------------------------------------------
    // Edit registry
    //
    // Public fields stay writable, so the engine records what every body looked
    // like at the end of the previous step. At the start of the next step
    // anything that differs was written from outside: the engine has not run yet
    // this step. The controlled setters bump a version counter, which lets the
    // registry skip the field comparison; a direct write is still caught by it.
    // That comparison is the documented cost of the direct-write path.
    // -----------------------------------------------------------------------
    struct FixtureState {
        std::uint64_t hash{0};
        Transform local{};
        float friction{0};
        float restitution{0};
        float threshold{0};
        std::uint32_t group{1};
        std::uint32_t mask{0xffffffffu};
        bool trigger{false};
    };
    // A single contiguous snapshot per body avoids an allocation and a
    // pointer chase for the common case of one default shape.
    struct BodyEditState {
        Transform transform{};
        BodyType type{};
        bool default_shape{};
        std::uint32_t transform_version{}, geometry_version{};
        FixtureState shape{};
    };
    mutable std::vector<BodyEditState> edit_states_;
    mutable std::vector<std::vector<FixtureState>> edit_fixtures_;
    mutable std::vector<std::uint32_t> dirty_stamp_;
    mutable std::size_t dirty_stamp_value_{0};
    mutable std::vector<std::size_t> dirty_bodies_;
    static FixtureState state_of(const Body &body, const Fixture &fixture, std::uint64_t hash) {
        return {hash,
                fixture.local,
                fixture.material.friction,
                fixture.material.restitution,
                fixture.restitution_threshold,
                fixture.collision_group,
                fixture.collision_mask,
                fixture.trigger};
    }
    static FixtureState state_of(const Body &body, std::uint64_t hash) {
        // The legacy body shape is exposed as a synthetic fixture whose local
        // offset is zero and whose threshold matches legacy_fixture().
        return {hash, {}, body.material.friction, body.material.restitution, 0.0f,
                body.collision_group, body.collision_mask, body.trigger};
    }
    template <class Snapshot>
    static bool state_matches(const Body &body, const Fixture &fixture, const Snapshot &state,
                              std::uint64_t hash) {
        return state.hash == hash && state.local.position == fixture.local.position &&
               state.local.angle == fixture.local.angle &&
               state.friction == fixture.material.friction &&
               state.restitution == fixture.material.restitution &&
               state.threshold == fixture.restitution_threshold &&
               state.group == fixture.collision_group && state.mask == fixture.collision_mask &&
               state.trigger == fixture.trigger;
    }
    static bool state_matches(const Body &body, const FixtureState &state, std::uint64_t hash) {
        return state.hash == hash && state.friction == body.material.friction &&
               state.restitution == body.material.restitution &&
               state.group == body.collision_group && state.mask == body.collision_mask &&
               state.trigger == body.trigger;
    }
    // Fast inline tag for Circle and Box avoids FNV-1a hashing on every step for
    // the 99% primitive case while remaining collision-free against general hashes.
    static std::uint64_t fast_circle_tag(float r) {
        return (1ull << 62) | std::uint64_t(std::bit_cast<std::uint32_t>(r));
    }
    static std::uint64_t fast_box_tag(Vec2 half_extents) {
        return (2ull << 62) |
               (std::uint64_t(std::bit_cast<std::uint32_t>(half_extents.x)) << 30) ^
               std::uint64_t(std::bit_cast<std::uint32_t>(half_extents.y));
    }
    std::uint64_t fast_shape_tag(const Body &body) const {
        if (const auto *c = std::get_if<Circle>(&body.shape))
            return fast_circle_tag(c->radius);
        if (const auto *b = std::get_if<Box>(&body.shape))
            return fast_box_tag(b->half_extents);
        return body_hash(body);
    }
    bool body_externally_edited(std::size_t index) const {
        const Body &body = *bodies_[index];
        const auto &state = edit_states_[index];
        if (body.transform_version != state.transform_version ||
            body.geometry_version != state.geometry_version ||
            body.type != state.type || body.use_default_shape != state.default_shape ||
            !same_transform(body.transform, state.transform))
            return true;
        if (body.use_default_shape)
            return !state_matches(body, state.shape, fast_shape_tag(body));
        const auto &snapshot = edit_fixtures_[index];
        if (snapshot.size() != body.fixtures.size())
            return true;
        for (std::size_t k = 0; k < snapshot.size(); ++k)
            if (!state_matches(body, *body.fixtures[k], snapshot[k], fixture_hash(*body.fixtures[k])))
                return true;
        return false;
    }
    void capture_edit_state_slot(std::size_t i) const {
        const Body &body = *bodies_[i];
        auto &state = edit_states_[i];
        state.transform = body.transform;
        state.type = body.type;
        state.default_shape = body.use_default_shape;
        state.transform_version = body.transform_version;
        state.geometry_version = body.geometry_version;
        if (body.use_default_shape) {
            state.shape = state_of(body, fast_shape_tag(body));
            return;
        }
        auto &snapshot = edit_fixtures_[i];
        snapshot.resize(body.fixtures.size());
        for (std::size_t k = 0; k < body.fixtures.size(); ++k)
            snapshot[k] = state_of(body, *body.fixtures[k], fixture_hash(*body.fixtures[k]));
    }
    void capture_edit_state() const {
        const std::size_t count = bodies_.size();
        const bool sparse = !edit_states_full_dirty_ && edit_states_.size() == count &&
                            edit_fixtures_.size() == count && nonstatic_slots_valid_ &&
                            !on_contact && !on_trigger && !on_pre_solve && !on_post_solve &&
                            !contact_filter && !on_joint_break;
        if (sparse) {
            for (std::uint32_t s : nonstatic_slots_)
                if (s < count)
                    capture_edit_state_slot(s);
            for (std::size_t s : dirty_bodies_)
                if (s < count)
                    capture_edit_state_slot(s);
            for (std::size_t s : edited_bodies_)
                if (s < count)
                    capture_edit_state_slot(s);
            edit_registry_covers_sync_ = (!broadphase_dirty_ && body_first_proxy_.size() == count);
            return;
        }
        edit_states_.resize(count);
        edit_fixtures_.resize(count);
        for (std::size_t i = 0; i < count; ++i)
            capture_edit_state_slot(i);
        edit_states_full_dirty_ = false;
        edit_registry_covers_sync_ = (!broadphase_dirty_ && body_first_proxy_.size() == count);
    }
    // Rebuild the dirty list for this step. Bodies the engine edited itself
    // (through integration or the position solve) happened after this snapshot,
    // so they are not reported here.
    void refresh_edit_registry() {
        idle_movers_.clear();
        idle_possible_ = all_sleeping_;
        ++dirty_stamp_value_;
        const std::uint32_t stamp = std::uint32_t(dirty_stamp_value_);
        dirty_bodies_.clear();
        const std::size_t count = bodies_.size();
        if (!config_.track_direct_field_writes) {
            if (dirty_stamp_.size() != count)
                dirty_stamp_.assign(count, 0);
            if (external_mutations_) {
                for (std::uint32_t s : external_mutations_->slots)
                    if (s < count) {
                        const std::uint8_t flags = external_mutations_->marked[s];
                        engine_mutations_.mark(s, flags);
                        if ((flags & MutationLog::kEdit) && dirty_stamp_[s] != stamp) {
                            dirty_stamp_[s] = stamp;
                            dirty_bodies_.push_back(s);
                        }
                    }
                external_mutations_->clear();
            }
            return;
        }
        if (edit_states_.size() != count) {
            edit_states_full_dirty_ = true;
            edit_registry_covers_sync_ = false;
            dirty_stamp_.assign(count, stamp);
            for (std::size_t i = 0; i < count; ++i)
                dirty_bodies_.push_back(i);
            return;
        }
        if (dirty_stamp_.size() != count)
            dirty_stamp_.assign(count, 0);
        for (std::size_t i = 0; i < count; ++i) {
            if (i + 8 < count)
                core::prefetch_read(bodies_[i + 8].get());
            if (body_externally_edited(i)) {
                dirty_stamp_[i] = stamp;
                dirty_bodies_.push_back(i);
            } else if (idle_possible_) {
                // Inspect forces and velocity while this body's fields are hot.
                idle_possible_ = collect_idle_motion(*bodies_[i]);
            }
        }
    }
    bool dirty(std::size_t index) const {
        return index < dirty_stamp_.size() && dirty_stamp_[index] == dirty_stamp_value_;
    }
    // O(1) re-evaluation of the filter rules of a cached contact. The fixture
    // tokens in the key identify the exact fixtures, so there is no need to walk
    // every fixture pair of the two bodies.
    bool contact_enabled(const Constraint &c) const {
        const auto *fa = reinterpret_cast<const Fixture *>(c.key[2]);
        const auto *fb = reinterpret_cast<const Fixture *>(c.key[3]);
        const bool trigger_a = fa ? fa->trigger : c.a->trigger;
        const bool trigger_b = fb ? fb->trigger : c.b->trigger;
        if (trigger_a || trigger_b)
            return false;
        const std::uint32_t group_a = fa ? fa->collision_group : c.a->collision_group;
        const std::uint32_t mask_a = fa ? fa->collision_mask : c.a->collision_mask;
        const std::uint32_t group_b = fb ? fb->collision_group : c.b->collision_group;
        const std::uint32_t mask_b = fb ? fb->collision_mask : c.b->collision_mask;
        if (!(group_a & mask_b) || !(group_b & mask_a))
            return false;
        if (!joint_collision_allowed(c.a, c.b))
            return false;
        if (!contact_filter)
            return true;
        Fixture legacy_a{}, legacy_b{};
        if (!fa) {
            legacy_a = legacy_fixture(*c.a);
            fa = &legacy_a;
        }
        if (!fb) {
            legacy_b = legacy_fixture(*c.b);
            fb = &legacy_b;
        }
        return contact_filter(*fa, *fb);
    }
    // Current content hash of the fixture a cached contact was built from,
    // without re-hashing a shape that has already been hashed this step.
    std::uint64_t cached_shape_hash(const Constraint &c, bool first) const {
        const bool default_shape = first ? c.default_a : c.default_b;
        if (default_shape)
            return body_hash(first ? *c.a : *c.b);
        const auto *fixture =
            reinterpret_cast<const Fixture *>(first ? c.key[2] : c.key[3]);
        return fixture ? fixture_hash(*fixture) : 0;
    }
    void invalidate_edited_contacts() {
        refresh_edit_registry();
        if (!contact_filter) {
            // No user callback: a step in which nothing was written from outside
            // does no cache work at all, and an external edit invalidates its
            // contacts outright. Warm-start impulses belong to the old state, so
            // keeping them across a teleport or an outline edit would be wrong.
            if (dirty_bodies_.empty())
                return;
            all_sleeping_ = false;
            contact_cache_.erase_if([&](const ContactKey &, const CachedContact &old) {
                auto &c = old.c;
                if (!c.a) return false;
                if (!dirty(c.a->slot) && !dirty(c.b->slot))
                    return false;
                if (c.a->type == BodyType::Dynamic)
                    c.a->wake();
                if (c.b->type == BodyType::Dynamic)
                    c.b->wake();
                return true;
            });
            return;
        }
        // An arbitrary user callback cannot be introspected, so while one is
        // installed every cached contact is revalidated each step. The per-
        // contact snapshots decide whether the geometry changed and the filter
        // rules are re-run in O(1) through the fixture tokens in the key.
        all_sleeping_ = false;
        contact_cache_.erase_if([&](const ContactKey &, const CachedContact &old) {
            auto &c = old.c;
            if (!c.a) return false;
            auto edited = [&](Body *body, bool first, const Transform &transform,
                              std::uint64_t saved, Transform local) {
                const bool default_shape = first ? c.default_a : c.default_b;
                return default_shape != body->use_default_shape ||
                       !same_transform(body->transform, transform) ||
                       cached_shape_hash(c, first) != saved ||
                       (!default_shape &&
                        !same_transform(reinterpret_cast<const Fixture *>(first ? c.key[2]
                                                                               : c.key[3])
                                            ->local,
                                        local));
            };
            const bool changed =
                edited(c.a, true, old.transform_a, old.shape_hash_a, c.fixture_a) ||
                edited(c.b, false, old.transform_b, old.shape_hash_b, c.fixture_b);
            if (!changed && contact_enabled(c))
                return false;
            if (c.a->type == BodyType::Dynamic)
                c.a->wake();
            if (c.b->type == BodyType::Dynamic)
                c.b->wake();
            return true;
        });
    }
    // Content hash of the shape a `visit_pairs` fixture stands for, routed
    // through the per-step memo instead of re-hashing the outline.
    std::uint64_t current_hash(const FixtureView &fixture) const {
        return fixture.fixture ? fixture_hash(*fixture.fixture) : body_hash(*fixture.body);
    }
    const Constraint *sleeping_cache(const FixtureView &a, const FixtureView &b,
                                    const CachedContact *cached) const {
        if (a.body->is_dynamic() || b.body->is_dynamic() || a.body->type == BodyType::Kinematic ||
            b.body->type == BodyType::Kinematic)
            return nullptr;
        if (!cached)
            return nullptr;
        const auto &old = *cached;
        // Bodies and shapes are publicly writable: exact snapshots invalidate
        // the sleep shortcut after teleports, geometry edits or fixture offsets.
        if (old.c.default_a != a.body->use_default_shape ||
            old.c.default_b != b.body->use_default_shape ||
            !same_transform(a.body->transform, old.transform_a) ||
            !same_transform(b.body->transform, old.transform_b) ||
            !same_transform(a.local, old.c.fixture_a) ||
            !same_transform(b.local, old.c.fixture_b) ||
            current_hash(a) != old.shape_hash_a || current_hash(b) != old.shape_hash_b)
            return nullptr;
        return &old.c;
    }
    const Constraint *geometry_cache(const FixtureView &a, const FixtureView &b,
                                    const CachedContact *cached) const {
        if (!cached)
            return nullptr;
        const auto &old = *cached;
        // Exact detection snapshots only: position correction, integration,
        // public geometry edits and fixture offset changes invalidate reuse.
        if (old.c.default_a != a.body->use_default_shape ||
            old.c.default_b != b.body->use_default_shape ||
            !same_transform(a.body->transform, old.c.detected_a) ||
            !same_transform(b.body->transform, old.c.detected_b) ||
            !same_transform(a.local, old.c.fixture_a) ||
            !same_transform(b.local, old.c.fixture_b) ||
            current_hash(a) != old.shape_hash_a || current_hash(b) != old.shape_hash_b)
            return nullptr;
        return &old.c;
    }
    bool translated_box_cache(const FixtureView &a, const FixtureView &b,
                              const CachedContact *cached, Constraint &result) const {
        if (!config_.translated_box_contacts || !cached || !cached->c.event_contact ||
            !std::holds_alternative<Box>(*a.shape) || !std::holds_alternative<Box>(*b.shape))
            return false;
        const auto &old = cached->c;
        if (a.body->transform.angle != 0 || b.body->transform.angle != 0 ||
            old.detected_a.angle != 0 || old.detected_b.angle != 0 || a.local.angle != 0 || b.local.angle != 0 ||
            !same_transform(a.local, old.fixture_a) || !same_transform(b.local, old.fixture_b) ||
            old.default_a != a.body->use_default_shape || old.default_b != b.body->use_default_shape ||
            current_hash(a) != old.shape_hash_a || current_hash(b) != old.shape_hash_b)
            return false;
        const Vec2 da = a.body->transform.position - old.detected_a.position;
        const Vec2 db = b.body->transform.position - old.detected_b.position;
        const Vec2 relative = db - da;
        if (relative.cross(old.normal) != 0)
            return false;
        const Vec2 delta = fixture_transform_view(b).position - fixture_transform_view(a).position;
        const Vec2 extent = std::get<Box>(*a.shape).half_extents + std::get<Box>(*b.shape).half_extents;
        const Vec2 depth{extent.x - std::abs(delta.x), extent.y - std::abs(delta.y)};
        const bool x_axis = std::abs(old.normal.x) == 1 && old.normal.y == 0;
        const bool y_axis = std::abs(old.normal.y) == 1 && old.normal.x == 0;
        if ((!x_axis && !y_axis) || delta.dot(old.normal) < 0 || depth.x <= 0 || depth.y <= 0 ||
            (x_axis ? depth.x >= depth.y : depth.y >= depth.x))
            return false;
        const float shift = relative.dot(old.normal);
        for (int k = 0; k < old.manifold.count; ++k)
            if (old.manifold.points[k].separation + shift > 0 ||
                old.manifold.points[k].separation + shift < -.02f)
                return false;
        result = old;
        const Vec2 translation = (da + db) * .5f;
        result.contact.point += translation;
        result.contact.penetration -= shift;
        for (int k = 0; k < result.manifold.count; ++k) {
            result.manifold.points[k].point += translation;
            result.manifold.points[k].separation += shift;
        }
        result.detected_a = a.body->transform;
        result.detected_b = b.body->transform;
        return true;
    }
    // -----------------------------------------------------------------------
    // Resting contacts
    //
    // A step in which no body that takes part in a contact moved, no candidate
    // pair was gained or lost, no public field was written and the world's
    // structure did not change cannot have altered a single contact. The build
    // from the previous step is then still exactly right, and the whole of
    // contact management -- pair enumeration, fixture pairing, filtering, the
    // manifold-reuse checks, the warm-start transfer and the cache round trip --
    // is skipped.
    //
    // Bodies that move without touching anything do not force a rebuild. A
    // kinematic platform patrolling a floor far from the stack leaves every
    // resting contact intact; only the cheap part (re-deriving the pair set) is
    // redone, so a body moving *into* range is still noticed.
    // -----------------------------------------------------------------------
    // Record what the contact set was derived from, so the next step can tell
    // whether it is still valid without re-deriving anything.
    void note_build(float dt) const {
        detected_revision_ = broadphase_revision_;
        built_body_count_ = bodies_.size();
        built_joint_count_ = joints_.size();
        built_with_filter_ = bool(contact_filter);
        built_dt_ = dt;
    }
    bool contacts_unchanged(float dt) const {
        if (joint_filter_changed_)
            return false;
        // An intervening query can consume the list of movers since detection.
        // Otherwise the next broad-phase sync still compares against that exact
        // pose and can prove that only isolated bodies moved.
        if (contacts_stale_ && detected_revision_ != broadphase_revision_)
            return false;
        if (contact_filter || broadphase_dirty_ || !dirty_bodies_.empty())
            return false;
        // Installing or removing the user filter flips every filter answer at
        // once, so the step that does it has to rebuild.
        if (built_with_filter_ != bool(contact_filter))
            return false;
        if (built_body_count_ != bodies_.size() || built_joint_count_ != joints_.size())
            return false;
        // A different timestep rescales the warm-start impulses and the
        // restitution targets, so it is a rebuild.
        if (dt != built_dt_)
            return false;
        // Refresh the pair set first: a pair that appeared or disappeared can
        // add or remove a contact, and a body moving *into* range shows up here.
        if (sync_broadphase())
            return false;
        // A body that moved while sharing no candidate pair with anyone cannot
        // have changed a contact. A neighbouring pair whose gap closed is caught
        // by the check above only if the pair itself is new; when it already
        // existed both endpoints are listed as partners and are rejected here.
        for (std::size_t index : edited_bodies_)
            if (index < neighbors_.size() && !neighbors_[index].empty())
                return false;
        return true;
    }
    // Narrow phase, manifold assembly and impulse transfer for one fixture
    // pair. Returns whether the pair contributes a constraint.
    //
    // `in_place` is the constraint this pair already owns, or nullptr when the
    // pair is being added. Refreshing an existing constraint writes it where it
    // already sits, reusing its point span whenever the new manifold is no
    // wider, so a pair that is merely re-detected relocates nothing. The
    // constraint array is the solve order, and keeping it stable is what lets a
    // refresh produce the same trajectory a full rebuild would.
    //
    // `refresh_conflict_` is set when an existing constraint cannot express the
    // new state in place: the pair separated, the manifold vanished, or its
    // event membership flipped. Those are the cases that need the array to grow
    // or shrink, and the caller answers them with a full rebuild.
    bool assemble_pair(std::size_t i, std::size_t j, const FixtureView &fa, const FixtureView &fb,
                       float dt, bool warm, Constraint *in_place, CachedContact *pair = nullptr,
                       std::size_t hint = std::size_t(-1)) {
        ++step_statistics_.fixture_pairs;
        if (!allowed(fa, fb) || fa.trigger || fb.trigger)
            return false;
        auto write_point = [&](std::size_t index, const ConstraintPoint &source) {
            auto p = points_.at(index);
            p.local_a = source.local_a;
            p.local_b = source.local_b;
            p.normal_impulse = source.normal_impulse;
            p.tangent_impulse = source.tangent_impulse;
            p.target = source.target;
            p.feature = source.feature;
        };
        auto remember = [&](Constraint &c, const ConstraintPoint *source, int count) {
            // Sleeping contacts do not need bounds work. If island
            // propagation wakes them below, -1 uses the full guard.
            c.projection_radius_a =
                config_.ccd.enabled && c.a->is_dynamic() ? body_projection_radius(i) : -1;
            c.projection_radius_b =
                config_.ccd.enabled && c.b->is_dynamic() ? body_projection_radius(j) : -1;
            c.count = count;
            if (pair) {
                const auto out = persistent_count_++;
                c.point_begin = int(2 * out);
                c.cache_slot = hint;
                if (out == constraints_.size()) {
                    if (out == constraints_.capacity()) {
                        const auto capacity = std::bit_ceil(out + 1);
                        constraints_.reserve(capacity);
                        points_.reserve(2 * capacity);
                    }
                    constraints_.emplace_back();
                }
                while (points_.size() < 2 * (out + 1)) points_.push({});
                for (int k = 0; k < count; ++k) {
                    write_point(2 * out + k, source[k]);
                    pair->points[k] = source[k];
                }
                pair->c = c;
                pair->dt = dt;
                pair->shape_hash_a = c.shape_hash_a;
                pair->shape_hash_b = c.shape_hash_b;
                constraints_[out] = c;
                return;
            }
            if (in_place && count <= in_place->count) {
                c.point_begin = in_place->point_begin;
                for (int k = 0; k < count; ++k)
                    write_point(std::size_t(c.point_begin + k), source[k]);
                *in_place = c;
                return;
            }
            c.point_begin = int(points_.size());
            for (int k = 0; k < count; ++k)
                points_.push(source[k]);
            if (in_place)
                *in_place = c;
            else
                constraints_.push_back(c);
        };
        const ContactKey pair_contact_key = contact_key(fa, fb);
        auto *old = pair ? (pair->c.a ? pair : nullptr) : contact_cache_.find(pair_contact_key);
        const auto *previous_contact = old;
        auto t_narrow = detail_clock();
        if (auto cached = sleeping_cache(fa, fb, previous_contact)) {
            step_statistics_.narrow_ms += milliseconds(t_narrow);
            ++step_statistics_.reused_manifolds;
            auto t_build2 = detail_clock();
            Constraint restored = *cached;
            restored.friction = std::sqrt(std::max(0.0f, fa.material.friction * fb.material.friction));
            remember(restored, previous_contact->points, restored.count);
            if (in_place && cached->event_contact != in_place->event_contact)
                refresh_conflict_ = true;
            if (!pair && cached->event_contact && !in_place && fa.fixture && fb.fixture)
                solid_contacts_.push_back(pair_contact_key);
            step_statistics_.assemble_ms += milliseconds(t_build2);
            ++step_statistics_.sleeping_contacts;
            return true;
        }
        Contact contact;
        const Transform ta = fixture_transform_view(fa), tb = fixture_transform_view(fb);
        const auto *geometry = geometry_cache(fa, fb, previous_contact);
        std::optional<Constraint> translated;
        if (!geometry && config_.translated_box_contacts) {
            translated.emplace();
            if (translated_box_cache(fa, fb, previous_contact, *translated)) {
                geometry = &*translated;
                ++step_statistics_.translated_manifolds;
            }
        }
        const bool both_dynamic = fa.body->type == BodyType::Dynamic && fb.body->type == BodyType::Dynamic;
        const bool box_faces = std::holds_alternative<Box>(*fa.shape) && std::holds_alternative<Box>(*fb.shape);
        const float spec_margin = speculative_margin(both_dynamic, box_faces);
        bool touching = false;
        bool event_contact = false;
        bool has_manifold = false;
        Manifold m{};
        if (geometry) {
            contact = geometry->contact;
            m = geometry->manifold;
            touching = true;
            has_manifold = true;
            event_contact = geometry->event_contact;
            ++step_statistics_.cached_manifolds;
            ++step_statistics_.reused_manifolds;
        } else {
            ++step_statistics_.narrow_tests;
            const float manifold_margin = std::max(0.002f, spec_margin);
            const float ccd_event_margin =
                config_.ccd.enabled ? 2.0f * config_.ccd.tolerance : 0.0f;
            const int prim = collide_primitive_manifold(*fa.shape, ta, *fb.shape, tb, spec_margin,
                                                        manifold_margin, ccd_event_margin, contact,
                                                        m, event_contact);
            if (prim == 1) {
                step_statistics_.narrow_ms += milliseconds(t_narrow);
                refresh_conflict_ |= in_place != nullptr;
                return false;
            }
            if (prim == 2) {
                touching = true;
                has_manifold = true;
            } else {
                touching = test(*fa.shape, ta, *fb.shape, tb, contact);
                event_contact = touching;
            }
        }
        step_statistics_.narrow_ms += milliseconds(t_narrow);
        auto t_build2 = detail_clock();
        if (!touching && ccd_detail::supported(*fa.shape) && ccd_detail::supported(*fb.shape)) {
            auto sep = ccd_detail::separation(*fa.shape, ta, *fb.shape, tb);
            if (sep.distance > spec_margin) {
                step_statistics_.assemble_ms += milliseconds(t_build2);
                refresh_conflict_ |= in_place != nullptr;
                return false;
            }
            contact = {sep.normal, sep.point, -sep.distance};
            touching = true;
            event_contact = config_.ccd.enabled && sep.distance <= 2 * config_.ccd.tolerance;
        }
        if (!touching) {
            step_statistics_.assemble_ms += milliseconds(t_build2);
            refresh_conflict_ |= in_place != nullptr;
            return false;
        }
        if (in_place && event_contact != in_place->event_contact)
            refresh_conflict_ = true;
        if (!pair && event_contact && !in_place && fa.fixture && fb.fixture)
            solid_contacts_.push_back(pair_contact_key);
        if (!warm && !in_place && on_contact_diagnostic && contact.penetration > 0)
            on_contact_diagnostic({fa.body, fb.body, fa.body->velocity, fb.body->velocity,
                                   contact.normal, contact.penetration, fa.body->transform,
                                   fb.body->transform, fa.body->transform, fb.body->transform,
                                   true});
        Constraint c;
        c.a = fa.body;
        c.b = fb.body;
        c.normal = contact.normal;
        c.shape_a = fa.shape;
        c.shape_b = fb.shape;
        c.fixture_a = fa.local;
        c.fixture_b = fb.local;
        c.detected_a = fa.body->transform;
        c.detected_b = fb.body->transform;
        c.contact = contact;
        c.event_contact = event_contact;
        c.key = pair_contact_key;
        c.default_a = c.a->use_default_shape;
        c.default_b = c.b->use_default_shape;
        c.shape_hash_a = current_hash(fa);
        c.shape_hash_b = current_hash(fb);
        c.friction = Material::combine_friction(fa.material, fb.material);
        if (!has_manifold)
            m = contact_manifold(*fa.shape, ta, *fb.shape, tb, contact.normal, contact.point,
                                 -contact.penetration, std::max(0.002f, spec_margin));
        c.manifold = m;
        if (m.count == 1 && fa.body->local_center == Vec2{} && fb.body->local_center == Vec2{} &&
            fa.local.position == Vec2{} && fb.local.position == Vec2{}) {
            if (const auto *ca = std::get_if<Circle>(fa.shape)) {
                if (const auto *cb = std::get_if<Circle>(fb.shape)) {
                    c.circle_circle = true;
                    c.circle_arm_a = ca->radius;
                    c.circle_arm_b = cb->radius;
                }
            }
        }
        // One rotation/centroid pair per constraint: every contact
        // point shares it, and the solver converts back for free.
        const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
        const Vec2 center_a = c.a->center_of_mass(rot_a);
        const Vec2 center_b = c.b->center_of_mass(rot_b);
        const Rot inv_a = inverse(rot_a), inv_b = inverse(rot_b);
        if (m.reference != ReferenceFace::None)
            c.local_normal = rotate(c.normal, m.reference == ReferenceFace::A ? inv_a : inv_b);
        ConstraintPoint built[2]{};
        for (int k = 0; k < m.count; ++k) {
            auto &p = built[k];
            auto &mp = m.points[k];
            p.feature = mp.feature;
            Vec2 pa = mp.point - c.normal * (mp.separation * 0.5f),
                 pb = mp.point + c.normal * (mp.separation * 0.5f);
            const Vec2 ra = pa - center_a, rb = pb - center_b;
            p.local_a = rotate(ra, inv_a);
            p.local_b = rotate(rb, inv_b);
            float speed = (point_velocity(*c.b, rb) - point_velocity(*c.a, ra)).dot(c.normal);
            p.target = -speed > std::max(1.0f, std::min(fa.restitution_threshold,
                                                        fb.restitution_threshold))
                           ? -Material::combine_restitution(fa.material, fb.material) * speed
                           : 0;
            if (old && old->c.normal.dot(c.normal) > 0.95f) {
                for (int n = 0; n < old->c.count; ++n) {
                    auto &prev = old->points[n];
                    if (prev.feature == p.feature &&
                        (prev.local_a - p.local_a).length_squared() < 0.04f &&
                        (prev.local_b - p.local_b).length_squared() < 0.04f) {
                        float ratio =
                            old->dt > 0 ? std::clamp(dt / old->dt, 0.0f, 2.0f) : 0;
                        p.normal_impulse = prev.normal_impulse * ratio;
                        p.tangent_impulse = prev.tangent_impulse * ratio;
                        break;
                    }
                }
            }
        }
        if (!m.count) {
            step_statistics_.assemble_ms += milliseconds(t_build2);
            refresh_conflict_ |= in_place != nullptr;
            return false;
        }
        if (on_pre_solve) {
            const float default_rest = std::max(fa.material.restitution, fb.material.restitution);
            PreSolveContact info{c.a, c.b, fa.fixture, fb.fixture, c.normal,
                                 m.points[0].point, m.points[0].separation,
                                 c.friction, default_rest, true};
            on_pre_solve(info);
            if (!info.enabled) {
                step_statistics_.assemble_ms += milliseconds(t_build2);
                refresh_conflict_ |= in_place != nullptr;
                return false;
            }
            c.friction = std::max(0.0f, info.friction);
            if (info.restitution != default_rest) {
                const float r_clamped = std::max(0.0f, info.restitution);
                const float thresh = std::max(1.0f, std::min(fa.restitution_threshold,
                                                             fb.restitution_threshold));
                for (int k = 0; k < m.count; ++k) {
                    const Vec2 ra = rotate(built[k].local_a, rot_a);
                    const Vec2 rb = rotate(built[k].local_b, rot_b);
                    const float speed =
                        (point_velocity(*c.b, rb) - point_velocity(*c.a, ra)).dot(c.normal);
                    built[k].target = -speed > thresh ? -r_clamped * speed : 0.0f;
                }
            }
        }
        remember(c, built, m.count);
        step_statistics_.assemble_ms += milliseconds(t_build2);
        return true;
    }
    // Bring the contacts of the bodies that moved up to date, in place.
    //
    // A step detects contacts twice: once before integration, and once after
    // it. The second pass exists to bring the manifolds, the anchors and the
    // restitution targets of the pairs that *moved* up to date; everything else
    // about them is already right. Rebuilding the whole contact set for that
    // re-ran the narrow phase, the filter and the fixture pairing for every
    // pair in the world, and moved every constraint in the array -- which is
    // the solve order.
    //
    // This pass visits only the candidate pairs of a body that moved, or that
    // was written from outside, and rewrites their constraints where they sit.
    // It refuses and defers to the full rebuild whenever the contact *set* has
    // to change: a pair that appeared or separated, a manifold that vanished,
    // or an event membership that flipped. Those are the cases where the array
    // has to grow or shrink, and they are rare next to a stack settling.
    bool refresh_moved_contacts(float dt, bool warm) {
        if (joint_filter_changed_)
            return false;
        if (!config_.incremental_contacts)
            return false;
        if (contact_filter || broadphase_dirty_ || constraints_.empty())
            return false;
        // Installing or removing the filter flips every filter answer at once.
        if (built_with_filter_ != bool(contact_filter))
            return false;
        if (built_body_count_ != bodies_.size() || built_joint_count_ != joints_.size())
            return false;
        if (dt != built_dt_)
            return false;
        // The candidate pair set is what decides whether a contact can appear
        // or disappear at all; when it changed, the full rebuild is the answer.
        if (sync_broadphase())
            return false;
        // A pair whose manifold narrows keeps its span, so the point store
        // cannot grow much -- but it cannot shrink either, and the way to
        // reclaim it is the rebuild this pass is avoiding. Defer once the waste
        // is larger than the live set.
        if (points_.size() > 4 * points_live_ + 1024)
            return false;
        // Every body whose pose or credentials the engine did not write itself:
        // the edit registry reports the external writes, the broad phase reports
        // what integration moved.
        ++refresh_stamp_value_;
        const std::uint32_t stamp = refresh_stamp_value_;
        if (refresh_stamp_.size() != bodies_.size())
            refresh_stamp_.assign(bodies_.size(), 0);
        auto &moved_list = moved_bodies_;
        moved_list.clear();
        for (std::size_t list = 0; list < 2; ++list) {
            const auto &indices = list ? dirty_bodies_ : edited_bodies_;
            for (std::size_t index : indices) {
                if (list == 1 && try_motion_gate_slow_body(index)) {
                    ++step_statistics_.gated_narrow_skips;
                    continue;
                }
                if (index < refresh_stamp_.size() && refresh_stamp_[index] != stamp) {
                    refresh_stamp_[index] = stamp;
                    moved_list.push_back(index);
                }
            }
        }
        if (moved_list.empty())
            return false;
        auto &affected = affected_pairs_;
        affected.clear();
        for (std::size_t index : moved_list) {
            if (index >= neighbors_.size())
                continue;
            for (std::size_t partner : neighbors_[index]) {
                // Adjacency is symmetric. Emit a moved/moved edge only from
                // its lower slot, so the count is exact before sorting.
                if (partner < index && refresh_stamp_[partner] == stamp)
                    continue;
                affected.emplace_back(std::min(index, partner), std::max(index, partner));
                if (affected.size() * 2 >= constraints_.size())
                    return false;
            }
        }
        if (affected.empty())
            return false;
        std::sort(affected.begin(), affected.end());
        refresh_conflict_ = false;
        // The constraint array is ordered by the candidate pair each constraint
        // came from, so a pair's constraints are contiguous and both lists can
        // be walked together. The pairs that did not move are stepped over
        // rather than rebuilt: saving and restoring their accumulators through
        // the cache would hand them exactly what they already hold.
        std::size_t live_points = 0;
        std::size_t cursor = 0;
        for (const auto &pair : affected) {
            const std::size_t i = pair.first, j = pair.second;
            while (cursor < constraints_.size() && pair_before(constraints_[cursor], i, j))
                live_points += std::size_t(constraints_[cursor++].count);
            const std::size_t begin = cursor;
            while (cursor < constraints_.size() && constraints_[cursor].a->slot == i &&
                   constraints_[cursor].b->slot == j)
                live_points += std::size_t(constraints_[cursor++].count);
            ++step_statistics_.candidate_pairs;
            const std::size_t end = cursor;
            std::size_t next = begin;
            visit_pair_views(*bodies_[i], *bodies_[j], [&](const FixtureView &fa, const FixtureView &fb) {
                if (next < end && constraints_[next].key == contact_key(fa, fb)) {
                    assemble_pair(i, j, fa, fb, dt, warm, &constraints_[next]);
                    ++next;
                    return;
                }
                // This fixture pair owns no constraint. If it touches now -- or
                // its filter answer flipped in a way the filter itself did not
                // report -- the array has to grow.
                if (assemble_pair(i, j, fa, fb, dt, warm, nullptr))
                    refresh_conflict_ = true;
                else
                    ++step_statistics_.fixture_pairs;
            });
            // A constraint whose fixture pair was not visited has lost its
            // reason to exist: the array has to shrink.
            if (next != end)
                refresh_conflict_ = true;
            if (refresh_conflict_)
                return false;
        }
        for (; cursor < constraints_.size(); ++cursor)
            live_points += std::size_t(constraints_[cursor].count);
        points_live_ = live_points;
        return true;
    }
    // Whether `c` belongs to a candidate pair ordered before `(i, j)`. The
    // constraint array follows the candidate visit order, which is ascending in
    // the lower body slot and then the higher one.
    static bool pair_before(const Constraint &c, std::size_t i, std::size_t j) {
        const std::size_t a = c.a->slot, b = c.b->slot;
        return a < i || (a == i && b < j);
    }
    // Everything a contact build does once the constraint array is final,
    // whichever pass produced it.
    std::size_t solver_contact_capacity_{};
    void reserve_solver_contacts(std::size_t count) {
        if (count <= solver_contact_capacity_) return;
        solver_contact_capacity_ = std::bit_ceil(count);
        const auto n = solver_contact_capacity_;
        active_constraints_.reserve(n);
        island_signature_.reserve(1 + n + joints_.size());
        previous_solver_signature_.reserve(1 + n + joints_.size());
        island_root_.reserve(n + joints_.size());
        island_constraints_.reserve(n);
        velocity_geometry_.reserve(n);
        if (config_.graph_colored_simd) {
            ordered_edges_.reserve(n);
            color_constraints_.reserve(n);
            packets_.reserve((n + packet_width - 1) / packet_width);
        }
    }
    void finish_contact_build(Clock::time_point start, double cache_before, float dt) {
        ccd_supports_dirty_ = true;
        auto wake_start = detail_clock();
        wake_connected();
        double wake_ms = milliseconds(wake_start);
        step_statistics_.sleeping_ms += wake_ms;
        if (solid_contacts_.size() > 1) std::sort(solid_contacts_.begin(), solid_contacts_.end());
        if (config_.single_detect) reserve_solver_contacts(constraints_.size());
        active_constraints_.clear();
        for (std::size_t i = 0; i < constraints_.size(); ++i)
            if (constraints_[i].a->is_dynamic() || constraints_[i].b->is_dynamic())
                active_constraints_.push_back(i);
        step_statistics_.active_constraints = active_constraints_.size();
        step_statistics_.constraints = constraints_.size();
        step_statistics_.detection_ms +=
            milliseconds(start) - wake_ms - (step_statistics_.cache_ms - cache_before);
        note_build(dt);
    }
    void build_constraints(float dt, bool warm, bool force_refresh = false) {
        ++step_statistics_.detection_passes;
        auto start = detail_clock();
        double cache_before = step_statistics_.cache_ms;
        if (!force_refresh && !on_pre_solve && contacts_unchanged(dt)) {
            contacts_stale_ = false;
            note_build(dt);
            ++step_statistics_.unchanged_contact_steps;
            step_statistics_.constraints = constraints_.size();
            step_statistics_.active_constraints = active_constraints_.size();
            return;
        }
        // A lightweight window may have synchronized several intermediate
        // poses. The latest edit list alone cannot describe all those movers.
        const bool full_refresh = contacts_stale_;
        contacts_stale_ = false;
        contact_build_ran_ = true;
        auto t_ids = detail_clock();
        // During the second solve, impulses are already in velocities. Transfer
        // accumulators but do not apply them again.
        if (!warm)
            save_constraints(dt);
        step_statistics_.save_ms += milliseconds(t_ids);
        // Only the pairs that moved need re-detecting, and they can be rewritten
        // where they are. When the contact *set* has to change instead, this
        // declines and the rebuild below does the job as before.
        if (config_.single_detect) {
            // Candidate pairs persist in the broad-phase adjacency lists.
            // Only the solver's dense prefix contains live manifolds.
            sync_broadphase();
            ++cache_generation_;
            persistent_count_ = 0;
            solid_contacts_.clear();
            pair_hints_.resize(bodies_.size());
            std::size_t visited = 0;
            auto process_single_pair = [&](std::size_t i, std::size_t j, std::vector<std::size_t> &hints,
                                           std::size_t &cursor) {
                ++step_statistics_.candidate_pairs;
                const Body &a_body = *bodies_[i], &b_body = *bodies_[j];
                if (!contact_filter && a_body.use_default_shape && b_body.use_default_shape) {
                    const auto *ca = std::get_if<Circle>(&a_body.shape);
                    const auto *cb = std::get_if<Circle>(&b_body.shape);
                    if (ca && cb) {
                        const bool dynamic_pair = a_body.type == BodyType::Dynamic &&
                                                  b_body.type == BodyType::Dynamic;
                        const float limit = ca->radius + cb->radius + speculative_margin(dynamic_pair);
                        const Vec2 d = b_body.transform.position - a_body.transform.position;
                        if (d.length_squared() > limit * limit) return;
                    }
                }
                visit_pair_views(*bodies_[i], *bodies_[j], [&](const FixtureView &a, const FixtureView &b) {
                    if (cursor == hints.size()) {
                        reserve_neighbor_row(hints);
                        hints.push_back(std::size_t(-1));
                    }
                    auto &hint = hints[cursor++];
                    auto &pair = contact_cache_.acquire(contact_key(a, b), hint);
                    pair.generation = cache_generation_;
                    if (!assemble_pair(i, j, a, b, dt, warm, nullptr, &pair, hint))
                        pair.c.a = nullptr;
                });
            };
            if (broadphase_candidate_count_ == 0) {
                visited = 0;
            } else if (nonstatic_slots_valid_ && nonstatic_slots_.size() * 4 < neighbors_.size()) {
                sparse_pairs_.clear();
                for (std::uint32_t i : nonstatic_slots_) {
                    if (i >= neighbors_.size()) continue;
                    for (std::size_t j : neighbors_[i]) {
                        if (bodies_[j]->type != BodyType::Static && j <= i)
                            continue;
                        sparse_pairs_.emplace_back(std::min<std::size_t>(i, j), std::max<std::size_t>(i, j));
                    }
                }
                std::sort(sparse_pairs_.begin(), sparse_pairs_.end());
                std::size_t idx = 0;
                while (idx < sparse_pairs_.size()) {
                    const std::size_t i = sparse_pairs_[idx].first;
                    auto &hints = pair_hints_[i];
                    std::size_t cursor = 0;
                    while (idx < sparse_pairs_.size() && sparse_pairs_[idx].first == i) {
                        process_single_pair(i, sparse_pairs_[idx].second, hints, cursor);
                        ++idx;
                    }
                    hints.resize(cursor);
                    visited += cursor;
                }
            } else {
                for (std::size_t i = 0; i < neighbors_.size(); ++i) {
                    auto &hints = pair_hints_[i];
                    std::size_t cursor = 0;
                    for (auto j : neighbors_[i]) {
                        if (j <= i) continue;
                        process_single_pair(i, j, hints, cursor);
                    }
                    hints.resize(cursor);
                    visited += cursor;
                }
            }
            if (contact_cache_.size() > visited)
                contact_cache_.erase_if([&](const ContactKey &, const CachedContact &p) {
                    return p.generation != cache_generation_;
                });
            constraints_.resize(persistent_count_);
            if (config_.adaptive.enabled && config_.adaptive.motion_gated_detection)
                capture_detect_transforms_all();
            finish_contact_build(start, cache_before, dt);
            return;
        }
        if (!full_refresh && refresh_moved_contacts(dt, warm)) {
            ++step_statistics_.refreshed_contact_steps;
            if (config_.adaptive.enabled && config_.adaptive.motion_gated_detection)
                capture_detect_transforms_for(moved_bodies_);
            finish_contact_build(start, cache_before, dt);
            return;
        }
        constraints_.clear();
        points_.clear();
        solid_contacts_.clear();
        auto t_pairs = detail_clock();
        refresh_conflict_ = false;
        for_each_candidate_pair([&](std::size_t i, std::size_t j) {
            ++step_statistics_.candidate_pairs;
            visit_pair_views(*bodies_[i], *bodies_[j], [&](const FixtureView &fa, const FixtureView &fb) {
                assemble_pair(i, j, fa, fb, dt, warm, nullptr);
            });
        });
        step_statistics_.pairs_ms += milliseconds(t_pairs);
        points_live_ = points_.size();
        if (config_.adaptive.enabled && config_.adaptive.motion_gated_detection)
            capture_detect_transforms_all();
        finish_contact_build(start, cache_before, dt);
    }
    // Re-apply the impulses accumulated by the previous solve to the velocities.
    // This is what lets a resting contact absorb gravity before CCD sees it, so
    // the resting fast path has to run it as well: skipping it would leave the
    // solver to rediscover the whole support impulse from scratch.
    void warm_start_contact(std::size_t i) {
        auto &c = constraints_[i];
        if (!c.a->is_dynamic() && !c.b->is_dynamic())
            return;
        const Rot rot_a = contact_rotation(*c.a), rot_b = contact_rotation(*c.b);
        for (int k = 0; k < c.count; ++k) {
            auto p = points_.at(std::size_t(c.point_begin + k));
            Vec2 ra = rotate(p.local_a, rot_a), rb = rotate(p.local_b, rot_b);
            if (p.normal_impulse > 0)
                ++step_statistics_.warm_started_points;
            apply(c, ra, rb,
                  c.normal * p.normal_impulse +
                      Vec2{-c.normal.y, c.normal.x} * p.tangent_impulse);
        }
    }
    void apply_warm_start() {
        for (auto i : active_constraints_)
            warm_start_contact(i);
    }
    // Sequential-impulse pass over every joint, run once per step before the
    // position integration. Springs settle in a single pass because their
    // softness is baked into the impulse they compute.
