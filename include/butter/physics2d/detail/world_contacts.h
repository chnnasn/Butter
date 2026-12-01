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
        if (constraints_.empty())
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
        if (write == constraints_.size())
            return;
        constraints_.resize(write);
        points_ = std::move(kept);
        points_live_ = points_.size();
        active_constraints_.clear();
        for (std::size_t i = 0; i < constraints_.size(); ++i)
            if (constraints_[i].a->is_dynamic() || constraints_[i].b->is_dynamic())
                active_constraints_.push_back(i);
        solid_contacts_.clear();
        for (const Constraint &c : constraints_)
            if (c.event_contact)
                solid_contacts_.push_back(c.key);
        std::sort(solid_contacts_.begin(), solid_contacts_.end());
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
        sync_transform_.resize(count);
        sync_type_.resize(count);
        sync_hash_.resize(count, 0);
        sync_default_.resize(count, 0);
        sync_sleeping_.resize(count, 0);
        sync_fixtures_.resize(count);
        edit_transform_.resize(count);
        edit_type_.resize(count);
        edit_transform_version_.resize(count, 0);
        edit_geometry_version_.resize(count, 0);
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
        if (broadphase_dirty_ || body_first_proxy_.size() != bodies_.size())
            return; // Nothing filed yet: the next sync builds it from the fixtures.
        const std::size_t index = body.slot;
        const float margin = fat_margin();
        drop_body_proxies(index);
        create_body_proxies(index, margin);
        if (config_.enable_broadphase)
            refresh_fat_neighbors(index);
        refresh_pairs(index, margin);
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
    // The legacy single-shape body has no Fixture of its own, so a temporary one
    // stands in for it. Both sides used to build that temporary unconditionally,
    // which meant two throwaway Fixture values (each carrying a Shape variant and
    // a Material) for every candidate pair even though the explicit-fixture case
    // never looks at them. They are now built only for the side that needs one.
    template <class F> static void visit_pairs(Body &a, Body &b, F &&fn) {
        if (a.use_default_shape && b.use_default_shape) {
            Fixture fa = legacy_fixture(a), fb = legacy_fixture(b);
            fn(fa, fb);
        } else if (a.use_default_shape) {
            Fixture fa = legacy_fixture(a);
            for (auto &y : b.fixtures)
                fn(fa, *y);
        } else if (b.use_default_shape) {
            Fixture fb = legacy_fixture(b);
            for (auto &x : a.fixtures)
                fn(*x, fb);
        } else
            for (auto &x : a.fixtures)
                for (auto &y : b.fixtures)
                    fn(*x, *y);
    }
    bool allowed(const Fixture &a, const Fixture &b) const {
        if (!(a.collision_group & b.collision_mask) || !(b.collision_group & a.collision_mask))
            return false;
        if (!joint_collision_allowed(a.body, b.body))
            return false;
        return !contact_filter || contact_filter(a, b);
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
    struct ConstraintPoint {
        Vec2 local_a{}, local_b{};
        float normal_impulse{}, tangent_impulse{}, target{};
        unsigned feature{};
    };
    using ContactKey = std::array<std::uintptr_t, 4>;
    // Structure-of-arrays storage for every live contact point. The solver
    // sweeps the whole point set twice per window with `solver_iterations`
    // each, and what that sweep touches splits cleanly in two:
    //
    //   hot  -- the accumulated impulses and the restitution target. Read and
    //           written on every visit of every iteration.
    //   cold -- the local anchors, which only the build, the warm start, the
    //           position pass and the cache save read, and the feature id,
    //           which only the warm-start match reads.
    //
    // The hot triple is therefore interleaved in one array, so one cache line
    // carries five points' worth of solver state instead of one field of five
    // points; the cold fields stay in their own arrays so they are not dragged
    // through the cache alongside each visit.
    struct ContactPoints {
        struct Hot {
            float normal_impulse{}, tangent_impulse{}, target{};
        };
        struct Point {
            Vec2 &local_a;
            Vec2 &local_b;
            float &normal_impulse;
            float &tangent_impulse;
            float &target;
            unsigned &feature;
        };
        struct ConstPoint {
            const Vec2 &local_a;
            const Vec2 &local_b;
            const float &normal_impulse;
            const float &tangent_impulse;
            const float &target;
            const unsigned &feature;
        };
        std::vector<Vec2> local_a, local_b;
        std::vector<Hot> hot;
        std::vector<unsigned> feature;
        void clear() {
            local_a.clear();
            local_b.clear();
            hot.clear();
            feature.clear();
        }
        std::size_t size() const { return local_a.size(); }
        void reserve(std::size_t count) {
            local_a.reserve(count);
            local_b.reserve(count);
            hot.reserve(count);
            feature.reserve(count);
        }
        void push(const ConstraintPoint &point) {
            local_a.push_back(point.local_a);
            local_b.push_back(point.local_b);
            hot.push_back({point.normal_impulse, point.tangent_impulse, point.target});
            feature.push_back(point.feature);
        }
        ConstraintPoint value(std::size_t index) const {
            return {local_a[index],      local_b[index],   hot[index].normal_impulse,
                    hot[index].tangent_impulse, hot[index].target, feature[index]};
        }
        Point at(std::size_t index) {
            return {local_a[index],      local_b[index],          hot[index].normal_impulse,
                    hot[index].tangent_impulse, hot[index].target,        feature[index]};
        }
        ConstPoint at(std::size_t index) const {
            return {local_a[index],      local_b[index],          hot[index].normal_impulse,
                    hot[index].tangent_impulse, hot[index].target,        feature[index]};
        }
    };
    struct Constraint {
        ContactKey key{};
        Body *a{}, *b{};
        Vec2 normal{};
        float friction{};
        float projection_radius_a{}, projection_radius_b{};
        int count{};
        int point_begin{};
        const Shape *shape_a{}, *shape_b{};
        // Content hashes captured when the constraint was built, so the cache
        // never has to re-hash an outline while saving or validating it.
        std::uint64_t shape_hash_a{}, shape_hash_b{};
        // Whether each endpoint used its legacy single shape when the key was
        // built. A change here makes the stored fixture tokens meaningless.
        bool default_a{}, default_b{};
        Transform fixture_a{}, fixture_b{};
        Transform detected_a{}, detected_b{};
        Contact contact{};
        Manifold manifold{};
        bool event_contact{};
    };
    struct CachedContact {
        Constraint c;
        // Warm-start snapshot of the contact points. The live points live in
        // the SoA store, which is rebuilt every detection pass, so the cache
        // keeps its own compact copy (never more than two points).
        ConstraintPoint points[2]{};
        float dt{};
        std::size_t generation{};
        // Content signatures instead of shape snapshots. Storing `Shape` by
        // value deep-copied every outline (a Mesh copied all of its triangles)
        // twice per contact per step, and comparing them walked all vertices.
        std::uint64_t shape_hash_a{}, shape_hash_b{};
        Transform transform_a{}, transform_b{};
    };
    // Open-addressed contact cache.
    //
    // This replaced std::map<ContactKey, CachedContact>. The red-black tree
    // allocated a node for every contact pair, compared four words per level,
    // and chased pointers on the hottest path of the step. The keys are four
    // pointers, so hashing them into a flat table turns every lookup into one
    // probe over a contiguous array.
    class FlatContactCache {
      public:
        enum : std::uint8_t { Empty = 0, Tombstone = 1, Occupied = 2 };
        struct Slot {
            ContactKey key{};
            CachedContact value{};
            std::uint8_t state{Empty};
        };

        std::size_t size() const { return size_; }
        std::size_t capacity() const { return slots_.size(); }
        void clear() {
            slots_.clear();
            size_ = 0;
            tombstones_ = 0;
        }
        bool contains(const ContactKey &key) const { return const_cast<FlatContactCache *>(this)->find(key) != nullptr; }
        CachedContact *find(const ContactKey &key) {
            if (slots_.empty())
                return nullptr;
            auto index = slot_of(key);
            for (std::size_t probe = 0; probe < slots_.size(); ++probe) {
                Slot &slot = slots_[index];
                if (slot.state == Empty)
                    return nullptr;
                if (slot.state == Occupied && slot.key == key)
                    return &slot.value;
                index = (index + 1) & (slots_.size() - 1);
            }
            return nullptr;
        }
        const CachedContact *find(const ContactKey &key) const {
            return const_cast<FlatContactCache *>(this)->find(key);
        }
        // Insert-or-get. The value is default constructed on first use.
        CachedContact &operator[](const ContactKey &key) {
            if (auto *existing = find(key))
                return *existing;
            if (slots_.empty())
                grow(64);
            else if ((size_ + tombstones_ + 1) * 10 >= slots_.size() * 7)
                grow((size_ + 1) * 10 >= slots_.size() * 7 ? slots_.size() * 2 : slots_.size());
            return insert(key).value;
        }
        template <class Predicate> void erase_if(Predicate predicate) {
            for (Slot &slot : slots_)
                if (slot.state == Occupied && predicate(slot.key, slot.value)) {
                    slot.state = Tombstone;
                    slot.value = {};
                    --size_;
                    ++tombstones_;
                }
        }
        template <class Visitor> void each(Visitor visitor) {
            for (Slot &slot : slots_)
                if (slot.state == Occupied)
                    visitor(slot.key, slot.value);
        }

      private:
        static std::uint64_t hash_key(const ContactKey &key) {
            std::uint64_t h = 1469598103934665603ull;
            for (auto word : key) {
                h ^= std::uint64_t(word);
                h *= 1099511628211ull;
            }
            h ^= h >> 29;
            h *= 0xbf58476d1ce4e5b9ull;
            h ^= h >> 32;
            return h;
        }
        std::size_t slot_of(const ContactKey &key) const {
            return std::size_t(hash_key(key) & (slots_.size() - 1));
        }
        Slot &insert(const ContactKey &key) {
            std::size_t index = slot_of(key);
            Slot *reusable = nullptr;
            for (;;) {
                Slot &slot = slots_[index];
                if (slot.state == Occupied) {
                    if (slot.key == key)
                        return slot;
                } else if (slot.state == Tombstone) {
                    if (!reusable)
                        reusable = &slot;
                } else
                    break;
                index = (index + 1) & (slots_.size() - 1);
            }
            // Prefer a tombstone already scanned: it keeps probe chains short.
            if (reusable) {
                reusable->key = key;
                reusable->value = {};
                reusable->state = Occupied;
                --tombstones_;
                ++size_;
                return *reusable;
            }
            Slot &slot = slots_[index];
            slot.key = key;
            slot.value = {};
            slot.state = Occupied;
            ++size_;
            return slot;
        }
        void grow(std::size_t capacity) {
            std::vector<Slot> old = std::move(slots_);
            slots_.assign(capacity, Slot{});
            size_ = 0;
            tombstones_ = 0;
            for (Slot &slot : old)
                if (slot.state == Occupied) {
                    Slot &target = insert(slot.key);
                    target.value = std::move(slot.value);
                }
        }
        std::vector<Slot> slots_;
        std::size_t size_{};
        std::size_t tombstones_{};
    };
    std::size_t cache_generation_{};
    FlatContactCache contact_cache_;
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
        auto start = Clock::now();
        ++cache_generation_;
        for (auto &c : constraints_) {
            auto &cached = contact_cache_[c.key];
            cached.c = c;
            cached.dt = dt;
            cached.generation = cache_generation_;
            // Copied, not recomputed: the hashes were captured once when the
            // constraint was built.
            cached.shape_hash_a = c.shape_hash_a;
            cached.shape_hash_b = c.shape_hash_b;
            cached.transform_a = c.a->transform;
            cached.transform_b = c.b->transform;
            for (int k = 0; k < c.count; ++k)
                cached.points[k] = points_.value(std::size_t(c.point_begin + k));
        }
        contact_cache_.erase_if([&](const ContactKey &, const CachedContact &item) {
            return item.generation != cache_generation_;
        });
        step_statistics_.cache_ms += milliseconds(start);
    }
    static ContactKey contact_key(const Fixture &a, const Fixture &b) {
        return {reinterpret_cast<std::uintptr_t>(a.body), reinterpret_cast<std::uintptr_t>(b.body),
                a.body->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&a),
                b.body->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&b)};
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
    mutable std::vector<Transform> edit_transform_;
    mutable std::vector<BodyType> edit_type_;
    mutable std::vector<std::uint32_t> edit_transform_version_, edit_geometry_version_;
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
    bool body_externally_edited(std::size_t index) const {
        const Body &body = *bodies_[index];
        // A controlled edit is authoritative, so the field comparison is skipped.
        if (body.transform_version != edit_transform_version_[index] ||
            body.geometry_version != edit_geometry_version_[index])
            return true;
        if (body.type != edit_type_[index] ||
            !same_transform(body.transform, edit_transform_[index]))
            return true;
        const auto &snapshot = edit_fixtures_[index];
        if (body.use_default_shape)
            return snapshot.empty() ||
                   !state_matches(body, snapshot.front(), body_hash(body));
        if (snapshot.size() != body.fixtures.size())
            return true;
        for (std::size_t k = 0; k < snapshot.size(); ++k)
            if (!state_matches(body, *body.fixtures[k], snapshot[k], fixture_hash(*body.fixtures[k])))
                return true;
        return false;
    }
    void capture_edit_state() const {
        const std::size_t count = bodies_.size();
        edit_transform_.resize(count);
        edit_type_.resize(count);
        edit_transform_version_.resize(count);
        edit_geometry_version_.resize(count);
        edit_fixtures_.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            const Body &body = *bodies_[i];
            edit_transform_[i] = body.transform;
            edit_type_[i] = body.type;
            edit_transform_version_[i] = body.transform_version;
            edit_geometry_version_[i] = body.geometry_version;
            auto &snapshot = edit_fixtures_[i];
            if (body.use_default_shape) {
                if (snapshot.empty())
                    snapshot.emplace_back();
                snapshot.resize(1);
                snapshot[0] = state_of(body, body_hash(body));
                continue;
            }
            snapshot.resize(body.fixtures.size());
            for (std::size_t k = 0; k < body.fixtures.size(); ++k)
                snapshot[k] = state_of(body, *body.fixtures[k], fixture_hash(*body.fixtures[k]));
        }
    }
    // Rebuild the dirty list for this step. Bodies the engine edited itself
    // (through integration or the position solve) happened after this snapshot,
    // so they are not reported here.
    void refresh_edit_registry() const {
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
        if (edit_transform_.size() != count) {
            dirty_stamp_.assign(count, stamp);
            for (std::size_t i = 0; i < count; ++i)
                dirty_bodies_.push_back(i);
            return;
        }
        if (dirty_stamp_.size() != count)
            dirty_stamp_.assign(count, 0);
        for (std::size_t i = 0; i < count; ++i)
            if (body_externally_edited(i)) {
                dirty_stamp_[i] = stamp;
                dirty_bodies_.push_back(i);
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
            contact_cache_.erase_if([&](const ContactKey &, const CachedContact &old) {
                auto &c = old.c;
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
        contact_cache_.erase_if([&](const ContactKey &, const CachedContact &old) {
            auto &c = old.c;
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
    std::uint64_t current_hash(const Fixture &fixture) const {
        return fixture.body->use_default_shape ? body_hash(*fixture.body) : fixture_hash(fixture);
    }
    const Constraint *sleeping_cache(const Fixture &a, const Fixture &b,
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
    const Constraint *geometry_cache(const Fixture &a, const Fixture &b,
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
    bool translated_box_cache(const Fixture &a, const Fixture &b, const CachedContact *cached,
                              Constraint &result) const {
        if (!config_.translated_box_contacts || !cached || !cached->c.event_contact ||
            !std::holds_alternative<Box>(a.shape) || !std::holds_alternative<Box>(b.shape))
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
        const Vec2 delta = fixture_transform(b).position - fixture_transform(a).position;
        const Vec2 extent = std::get<Box>(a.shape).half_extents + std::get<Box>(b.shape).half_extents;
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
        built_body_count_ = bodies_.size();
        built_joint_count_ = joints_.size();
        built_with_filter_ = bool(contact_filter);
        built_dt_ = dt;
    }
    bool contacts_unchanged(float dt) const {
        if (joint_filter_changed_)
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
    bool assemble_pair(std::size_t i, std::size_t j, Fixture &fa, Fixture &fb, float dt, bool warm,
                       Constraint *in_place) {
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
        auto remember = [&](Constraint c, const ConstraintPoint *source, int count) {
            auto radius = [&](std::size_t index) {
                const auto &bounds = body_bounds_[index];
                auto center = bodies_[index]->transform.position;
                Vec2 reach{std::max(std::abs(bounds.min.x - center.x),
                                    std::abs(bounds.max.x - center.x)),
                           std::max(std::abs(bounds.min.y - center.y),
                                    std::abs(bounds.max.y - center.y))};
                // The full body's expanded AABB includes every fixture.
                // Its corner radius encloses any subsequent rotation.
                return reach.length() * 1.001f + 0.001f;
            };
            // Sleeping contacts do not need bounds work. If island
            // propagation wakes them below, -1 uses the full guard.
            c.projection_radius_a = config_.ccd.enabled && c.a->is_dynamic() ? radius(i) : -1;
            c.projection_radius_b = config_.ccd.enabled && c.b->is_dynamic() ? radius(j) : -1;
            c.count = count;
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
        auto *old = contact_cache_.find(contact_key(fa, fb));
        const auto *previous_contact = old;
        auto t_narrow = detail_clock();
        if (auto cached = sleeping_cache(fa, fb, previous_contact)) {
            step_statistics_.narrow_ms += milliseconds(t_narrow);
            ++step_statistics_.reused_manifolds;
            auto t_build2 = detail_clock();
            remember(*cached, previous_contact->points, cached->count);
            (in_place ? *in_place : constraints_.back()).friction =
                std::sqrt(std::max(0.0f, fa.material.friction * fb.material.friction));
            if (in_place && cached->event_contact != in_place->event_contact)
                refresh_conflict_ = true;
            if (cached->event_contact && !in_place)
                solid_contacts_.push_back(contact_key(fa, fb));
            step_statistics_.assemble_ms += milliseconds(t_build2);
            ++step_statistics_.sleeping_contacts;
            return true;
        }
        Contact contact;
        auto ta = fixture_transform(fa), tb = fixture_transform(fb);
        const auto *geometry = geometry_cache(fa, fb, previous_contact);
        std::optional<Constraint> translated;
        if (!geometry && config_.translated_box_contacts) {
            translated.emplace();
            if (translated_box_cache(fa, fb, previous_contact, *translated)) {
                geometry = &*translated;
                ++step_statistics_.translated_manifolds;
            }
        }
        bool touching;
        if (geometry) {
            contact = geometry->contact;
            touching = true;
            ++step_statistics_.cached_manifolds;
            ++step_statistics_.reused_manifolds;
        } else {
            ++step_statistics_.narrow_tests;
            touching = test(fa.shape, ta, fb.shape, tb, contact);
        }
        step_statistics_.narrow_ms += milliseconds(t_narrow);
        auto t_build2 = detail_clock();
        bool event_contact = geometry ? geometry->event_contact : touching;
        if (!touching && ccd_detail::supported(fa.shape) && ccd_detail::supported(fb.shape)) {
            auto sep = ccd_detail::separation(fa.shape, ta, fb.shape, tb);
            const float spec_margin = speculative_margin();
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
        if (event_contact && !in_place)
            solid_contacts_.push_back(contact_key(fa, fb));
        if (!warm && !in_place && on_contact_diagnostic && contact.penetration > 0)
            on_contact_diagnostic({fa.body, fb.body, fa.body->velocity, fb.body->velocity,
                                   contact.normal, contact.penetration, fa.body->transform,
                                   fb.body->transform, fa.body->transform, fb.body->transform,
                                   true});
        Constraint c;
        c.a = fa.body;
        c.b = fb.body;
        c.normal = contact.normal;
        c.shape_a = fa.body->use_default_shape ? &fa.body->shape : &fa.shape;
        c.shape_b = fb.body->use_default_shape ? &fb.body->shape : &fb.shape;
        c.fixture_a = fa.local;
        c.fixture_b = fb.local;
        c.detected_a = fa.body->transform;
        c.detected_b = fb.body->transform;
        c.contact = contact;
        c.event_contact = event_contact;
        c.key = {reinterpret_cast<std::uintptr_t>(c.a),
                 reinterpret_cast<std::uintptr_t>(c.b),
                 c.a->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&fa),
                 c.b->use_default_shape ? 0 : reinterpret_cast<std::uintptr_t>(&fb)};
        c.default_a = c.a->use_default_shape;
        c.default_b = c.b->use_default_shape;
        c.shape_hash_a = c.default_a ? body_hash(*c.a) : fixture_hash(fa);
        c.shape_hash_b = c.default_b ? body_hash(*c.b) : fixture_hash(fb);
        c.friction = std::sqrt(std::max(0.0f, fa.material.friction * fb.material.friction));
        auto m = geometry ? geometry->manifold
                          : contact_manifold(fa.shape, ta, fb.shape, tb, contact.normal,
                                             contact.point, -contact.penetration,
                                             std::max(0.002f, speculative_margin()));
        c.manifold = m;
        // One rotation/centroid pair per constraint: every contact
        // point shares it, and the solver converts back for free.
        const Rot rot_a(c.a->transform.angle), rot_b(c.b->transform.angle);
        const Vec2 center_a = c.a->center_of_mass(rot_a);
        const Vec2 center_b = c.b->center_of_mass(rot_b);
        const Rot inv_a = inverse(rot_a), inv_b = inverse(rot_b);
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
                           ? -std::max(fa.material.restitution, fb.material.restitution) * speed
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
            for (std::size_t index : indices)
                if (index < refresh_stamp_.size() && refresh_stamp_[index] != stamp) {
                    refresh_stamp_[index] = stamp;
                    moved_list.push_back(index);
                }
        }
        if (moved_list.empty())
            return false;
        auto &affected = affected_pairs_;
        affected.clear();
        for (std::size_t index : moved_list) {
            if (index >= neighbors_.size())
                continue;
            for (std::size_t partner : neighbors_[index])
                affected.push_back({std::min(index, partner), std::max(index, partner)});
        }
        std::sort(affected.begin(), affected.end());
        affected.erase(std::unique(affected.begin(), affected.end()), affected.end());
        // When nearly every pair moved there is nothing to step over: the
        // rebuild is the cheaper of the two, and it is also what the counters
        // of a fully active scene have always described.
        if (affected.size() * 2 >= constraints_.size())
            return false;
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
            visit_pairs(*bodies_[i], *bodies_[j], [&](Fixture &fa, Fixture &fb) {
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
    void finish_contact_build(Clock::time_point start, double cache_before, float dt, bool warm) {
        auto wake_start = Clock::now();
        wake_connected();
        double wake_ms = milliseconds(wake_start);
        step_statistics_.sleeping_ms += wake_ms;
        std::sort(solid_contacts_.begin(), solid_contacts_.end());
        active_constraints_.clear();
        for (std::size_t i = 0; i < constraints_.size(); ++i)
            if (constraints_[i].a->is_dynamic() || constraints_[i].b->is_dynamic())
                active_constraints_.push_back(i);
        step_statistics_.active_constraints = active_constraints_.size();
        if (warm)
            apply_warm_start();
        step_statistics_.constraints = constraints_.size();
        step_statistics_.detection_ms +=
            milliseconds(start) - wake_ms - (step_statistics_.cache_ms - cache_before);
        note_build(dt);
    }
    void build_constraints(float dt, bool warm) {
        auto start = Clock::now();
        double cache_before = step_statistics_.cache_ms;
        if (contacts_unchanged(dt)) {
            ++step_statistics_.unchanged_contact_steps;
            step_statistics_.constraints = constraints_.size();
            step_statistics_.active_constraints = active_constraints_.size();
            // The manifolds, filter answers and accumulated impulses are all
            // still right, but the warm start is a *per-step* application: the
            // solver expects gravity to have been absorbed before it runs, so
            // the retained impulses have to be pushed into the velocities here
            // exactly as a rebuild would have.
            if (warm)
                apply_warm_start();
            return;
        }
        contact_build_ran_ = true;
        auto t_ids = Clock::now();
        // During the second solve, impulses are already in velocities. Transfer
        // accumulators but do not apply them again.
        if (!warm)
            save_constraints(dt);
        step_statistics_.save_ms += milliseconds(t_ids);
        // Only the pairs that moved need re-detecting, and they can be rewritten
        // where they are. When the contact *set* has to change instead, this
        // declines and the rebuild below does the job as before.
        if (refresh_moved_contacts(dt, warm)) {
            ++step_statistics_.refreshed_contact_steps;
            finish_contact_build(start, cache_before, dt, warm);
            return;
        }
        constraints_.clear();
        points_.clear();
        solid_contacts_.clear();
        auto t_pairs = Clock::now();
        refresh_conflict_ = false;
        for_each_candidate_pair([&](std::size_t i, std::size_t j) {
            ++step_statistics_.candidate_pairs;
            visit_pairs(*bodies_[i], *bodies_[j], [&](Fixture &fa, Fixture &fb) {
                assemble_pair(i, j, fa, fb, dt, warm, nullptr);
            });
        });
        step_statistics_.pairs_ms += milliseconds(t_pairs);
        points_live_ = points_.size();
        finish_contact_build(start, cache_before, dt, warm);
    }
    // Re-apply the impulses accumulated by the previous solve to the velocities.
    // This is what lets a resting contact absorb gravity before CCD sees it, so
    // the resting fast path has to run it as well: skipping it would leave the
    // solver to rediscover the whole support impulse from scratch.
    void apply_warm_start() {
        for (auto i : active_constraints_) {
            auto &c = constraints_[i];
            if (!c.a->is_dynamic() && !c.b->is_dynamic())
                continue;
            const Rot rot_a(c.a->transform.angle), rot_b(c.b->transform.angle);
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
    }
    // Sequential-impulse pass over every joint, run once per step before the
    // position integration. Springs settle in a single pass because their
    // softness is baked into the impulse they compute.
