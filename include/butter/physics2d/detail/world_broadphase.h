#ifndef BUTTER_PHYSICS2D_WORLD_IMPL
#error "Internal header: include <butter/physics2d/world.h> instead."
#endif

    friend class BodyBuilder;
    Config config_;
    struct BodyDeleter {
        core::ObjectPool<Body> *pool{};
        void operator()(Body *p) const noexcept {
            if (!p) return;
            if (pool) pool->destroy(p);
            else delete p;
        }
    };
    using BodyPtr = std::unique_ptr<Body, BodyDeleter>;
    std::unique_ptr<core::ObjectPool<Body>> body_pool_;
    std::vector<BodyPtr> bodies_;
    BodyPtr allocate_body() {
        if (!body_pool_)
            body_pool_ = std::make_unique<core::ObjectPool<Body>>(256);
        return BodyPtr(body_pool_->create(), BodyDeleter{body_pool_.get()});
    }
    struct Identity { Body *body{}; std::uint64_t generation{}; };
    std::vector<Identity> identities_;
    std::vector<std::uint32_t> free_identities_;
    inline static std::atomic<std::uint64_t> next_world_identity_{1};
    std::unique_ptr<std::uint64_t> world_identity_{
        std::make_unique<std::uint64_t>(next_world_identity_.fetch_add(1))};
    mutable std::unique_ptr<MutationLog> external_mutations_{std::make_unique<MutationLog>()};
    mutable MutationLog engine_mutations_;
    std::uint64_t generation_counter_{0};
    std::vector<std::unique_ptr<DistanceJoint>> joints_;
    std::vector<std::uint64_t> excluded_joint_pairs_;
    std::vector<std::uint64_t> previous_excluded_joint_pairs_;
    std::vector<std::uint8_t> cached_joint_collide_;
    bool joint_filter_dirty_{true};
    bool joint_filter_changed_{false};
    mutable bool dynamic_bodies_dirty_{true};
    std::vector<Body *> cached_dynamic_bodies_;
    void refresh_joint_filter() {
        if (joints_.empty() && excluded_joint_pairs_.empty() &&
            previous_excluded_joint_pairs_.empty()) {
            joint_filter_changed_ = false;
            joint_filter_dirty_ = false;
            return;
        }
        if (!joint_filter_dirty_ && joints_.size() == cached_joint_collide_.size()) {
            bool unchanged = true;
            for (std::size_t i = 0; i < joints_.size(); ++i) {
                if (cached_joint_collide_[i] != std::uint8_t(joints_[i]->collide_connected)) {
                    unchanged = false;
                    break;
                }
            }
            if (unchanged) {
                joint_filter_changed_ = false;
                return;
            }
        }
        joint_filter_dirty_ = false;
        cached_joint_collide_.resize(joints_.size());
        for (std::size_t i = 0; i < joints_.size(); ++i)
            cached_joint_collide_[i] = std::uint8_t(joints_[i]->collide_connected);
        previous_excluded_joint_pairs_.swap(excluded_joint_pairs_);
        excluded_joint_pairs_.clear();
        for (const auto &joint : joints_)
            if (!joint->collide_connected && joint->a && joint->b)
                excluded_joint_pairs_.push_back(pair_key(std::min(joint->a->identity_slot, joint->b->identity_slot),
                                                        std::max(joint->a->identity_slot, joint->b->identity_slot)));
        std::sort(excluded_joint_pairs_.begin(), excluded_joint_pairs_.end());
        excluded_joint_pairs_.erase(std::unique(excluded_joint_pairs_.begin(), excluded_joint_pairs_.end()),
                                    excluded_joint_pairs_.end());
        joint_filter_changed_ = previous_excluded_joint_pairs_ != excluded_joint_pairs_;
        if (joint_filter_changed_) {
            auto wake_pair = [&](std::uint64_t key) {
                const auto [a, b] = unpack_key(key);
                for (auto index : {a, b})
                    if (index < identities_.size() && identities_[index].body)
                        wake_neighbors(*identities_[index].body);
            };
            for (auto key : previous_excluded_joint_pairs_)
                if (!std::binary_search(excluded_joint_pairs_.begin(), excluded_joint_pairs_.end(), key))
                    wake_pair(key);
            for (auto key : excluded_joint_pairs_)
                if (!std::binary_search(previous_excluded_joint_pairs_.begin(), previous_excluded_joint_pairs_.end(), key))
                    wake_pair(key);
        }
    }
    bool joint_collision_allowed(const Body *a, const Body *b) const {
        ++step_statistics_.joint_filter_checks;
        return !std::binary_search(excluded_joint_pairs_.begin(), excluded_joint_pairs_.end(),
                                   pair_key(std::min(a->identity_slot, b->identity_slot), std::max(a->identity_slot, b->identity_slot)));
    }
    // Solver islands, rebuilt whenever the active constraint set changes. The
    // scratch arrays live here so a steady step allocates nothing.
    std::vector<SolverIsland> solver_islands_;
    std::vector<std::array<std::size_t, 4>> island_signature_, previous_solver_signature_;
    // Compact hot state for contact sweeps. Only participating bodies are
    // gathered/scattered; cold shape, callback and fixture data stay in Body.
    struct SolverBody {
        Vec2 velocity{};
        float angular_velocity{}, inverse_mass{}, inverse_inertia{};
    };
    std::vector<SolverBody> solver_bodies_;
    std::vector<Body *> solver_body_list_;
    std::vector<std::uint32_t> solver_body_stamps_;
    std::uint32_t solver_body_epoch_{0};
    bool velocity_buffer_active_{false};
    void begin_velocity_buffer() {
        velocity_buffer_active_ = config_.buffered_velocities && !config_.interleave_joints;
        if (!velocity_buffer_active_)
            return;
        solver_bodies_.resize(bodies_.size());
        solver_body_stamps_.resize(bodies_.size(), 0);
        if (++solver_body_epoch_ == 0) {
            std::fill(solver_body_stamps_.begin(), solver_body_stamps_.end(), 0);
            ++solver_body_epoch_;
        }
        solver_body_list_.clear();
        auto gather = [&](Body &b) {
            if (solver_body_stamps_[b.slot] == solver_body_epoch_)
                return;
            solver_body_stamps_[b.slot] = solver_body_epoch_;
            const bool moving = b.type != BodyType::Static && !b.sleeping;
            solver_bodies_[b.slot] = {moving ? b.velocity : Vec2{}, moving ? b.angular_velocity : 0,
                                      inv_mass(b), inv_inertia(b)};
            solver_body_list_.push_back(&b);
        };
        for (auto index : active_constraints_) {
            gather(*constraints_[index].a);
            gather(*constraints_[index].b);
        }
    }
    void begin_joint_velocity_buffer() {
        velocity_buffer_active_ = config_.buffered_velocities;
        if (!velocity_buffer_active_)
            return;
        solver_bodies_.resize(bodies_.size());
        solver_body_stamps_.resize(bodies_.size(), 0);
        if (++solver_body_epoch_ == 0) {
            std::fill(solver_body_stamps_.begin(), solver_body_stamps_.end(), 0);
            ++solver_body_epoch_;
        }
        solver_body_list_.clear();
        auto gather = [&](Body &b) {
            if (solver_body_stamps_[b.slot] == solver_body_epoch_)
                return;
            solver_body_stamps_[b.slot] = solver_body_epoch_;
            const bool moving = b.type != BodyType::Static && !b.sleeping;
            solver_bodies_[b.slot] = {moving ? b.velocity : Vec2{}, moving ? b.angular_velocity : 0,
                                      inv_mass(b), inv_inertia(b)};
            solver_body_list_.push_back(&b);
        };
        for (const SolverIsland &island : solver_islands_) {
            for (std::size_t k = island.joint_begin; k < island.joint_end; ++k) {
                const auto &j = *joints_[island_joints_[k]];
                if (j.a)
                    gather(*j.a);
                if (j.b)
                    gather(*j.b);
            }
        }
    }
    void end_velocity_buffer() {
        if (!velocity_buffer_active_)
            return;
        for (Body *b : solver_body_list_)
            if (b->is_dynamic()) {
                b->velocity = solver_bodies_[b->slot].velocity;
                b->angular_velocity = solver_bodies_[b->slot].angular_velocity;
            }
        velocity_buffer_active_ = false;
    }
    Vec2 solver_point_velocity(const Body &b, Vec2 r) const {
        if (!velocity_buffer_active_)
            return point_velocity(b, r);
        const auto &s = solver_bodies_[b.slot];
        return s.velocity + Vec2{-s.angular_velocity * r.y, s.angular_velocity * r.x};
    }
    std::vector<std::size_t> island_constraints_; // positions in active_constraints_
    std::vector<std::size_t> island_joints_;      // indices into joints_
    std::vector<std::size_t> island_root_, island_cursor_;
    std::vector<std::size_t> island_constraint_counts_, island_constraint_starts_;
    std::vector<std::size_t> island_joint_counts_, island_joint_starts_;
    std::vector<std::uint64_t> active_triggers_{};
    mutable std::size_t broadphase_candidate_count_{0};
    static std::uint64_t pair_key(std::size_t i, std::size_t j) {
        return (std::uint64_t(i) << 32) | std::uint64_t(j);
    }
    static std::pair<std::size_t, std::size_t> unpack_key(std::uint64_t key) {
        return {std::size_t(key >> 32), std::size_t(key & 0xffffffffu)};
    }
    void emit_trigger(Body &a, Body &b, bool enter) {
        CallbackLock lock(locked_);
        if (a.trigger)
            on_trigger(a, b, enter);
        else
            on_trigger(b, a, enter);
    }
    // -----------------------------------------------------------------------
    // Broad phase
    //
    // One proxy per fixture over a single dynamic AABB tree, plus a candidate
    // pair set that is maintained incrementally.
    //
    // The old version recomputed every body's AABB on every pass and, once any
    // single body moved, re-queried the tree for every dynamic body and then
    // sorted and deduplicated the whole candidate list. The work was therefore
    // global even when one object moved on a large map. Here a body's proxies
    // are only re-filed when its public state actually changed, and only the
    // pairs that touch a changed body are re-derived, so per-step cost follows
    // the number of moving bodies instead of the world size.
    //
    // Proxies are created per fixture rather than per body. A compound body
    // whose fixtures sit far apart used to file one enormous union box, which
    // produced candidates for everything in the gap between them.
    // -----------------------------------------------------------------------
    static constexpr std::uint32_t kNoFixture = 0xffffffffu;
    struct Proxy {
        std::uint32_t node{DynamicTree::null_node};
        std::uint32_t body{0};
        std::uint32_t fixture{kNoFixture}; // kNoFixture = the legacy body shape
        std::uint32_t next{kNoFixture};    // intrusive list of one body's proxies
        AABB tight{};
    };
    mutable std::vector<Proxy> proxies_;
    mutable DynamicTree tree_;
    mutable StaticBvh2D static_bvh_;
    mutable bool static_bvh_dirty_{true};
    mutable bool all_bodies_static_{false};
    mutable std::vector<std::uint32_t> nonstatic_slots_;
    mutable bool nonstatic_slots_valid_{false};
    mutable std::size_t static_event_body_count_{0};
    mutable bool edit_registry_covers_sync_{false};
    mutable bool edit_states_full_dirty_{true};
    mutable std::vector<std::uint32_t> sync_inspect_stamp_;
    mutable std::uint32_t sync_inspect_epoch_{0};
    mutable std::vector<std::pair<std::size_t, std::size_t>> sparse_pairs_;
    mutable std::vector<std::uint32_t> body_first_proxy_;
    // Last state each body was filed under. These snapshots are what make a
    // direct public field write detectable without recomputing every AABB: the
    // world compares them per body and only pays the geometry work for the ones
    // that differ. A controlled setter (Body::set_position and friends) still
    // has to be seen here, so the compare is the documented cost of the
    // direct-write compatibility path; the version counters on Body/Fixture let
    // callers of the setter skip nothing but let the engine skip *derived* work.
    mutable std::vector<Transform> sync_transform_;
    mutable std::vector<BodyType> sync_type_;
    mutable std::vector<std::uint64_t> sync_hash_;
    mutable std::vector<char> sync_default_;
    mutable std::vector<char> sync_sleeping_;
    // One entry per fixture, or a single synthetic entry for the legacy
    // single-shape body. The same table serves the broad phase (content hash and
    // local offset), the position-correction obstacle index and the per-step
    // edit registry, so a body's public state is captured once.
    mutable std::vector<std::vector<FixtureState>> sync_fixtures_;
    mutable std::vector<AABB> body_bounds_; // fattened union bounds, by body slot
    mutable std::vector<float> body_radius_; // cached projection radius from body_bounds_
    float compute_body_radius(std::size_t index) const {
        const auto &bounds = body_bounds_[index];
        const auto center = bodies_[index]->transform.position;
        const Vec2 reach{std::max(std::abs(bounds.min.x - center.x),
                                  std::abs(bounds.max.x - center.x)),
                         std::max(std::abs(bounds.min.y - center.y),
                                  std::abs(bounds.max.y - center.y))};
        return reach.length() * 1.001f + 0.001f;
    }
    // Persistent candidate pairs. `neighbors_[i]` is the sorted partner list of
    // body i; the candidate set is exactly { (i, j) : j in neighbors_[i], j > i }.
    // Keeping it sorted means the stream handed to the solver is in the same
    // order the old sorted flat list used, so trajectories do not change.
    mutable std::vector<std::vector<std::size_t>> neighbors_;
    // Symmetric fat-box adjacency superset. Updated only when a body's proxy
    // actually leaves its fat box (or changes type/fixtures), so moving bodies
    // that stay inside their fat box refresh `neighbors_` against their tiny
    // local fat-partner list instead of traversing `tree_` every step.
    mutable std::vector<std::vector<std::size_t>> fat_neighbors_;
    mutable std::vector<std::size_t> edited_bodies_, fresh_neighbors_, pair_removed_,
        pair_added_;
    // Mark partners already found during the current fat-box query.
    mutable std::vector<std::uint32_t> pair_stamp_;
    mutable std::size_t pair_stamp_value_{0};
    // Same idea for "is this body in the list I am currently rebuilding".
    mutable std::vector<std::uint32_t> member_stamp_;
    mutable std::size_t member_stamp_value_{0};
    mutable std::vector<std::uint32_t> query_stamp_;
    mutable std::size_t query_stamp_value_{0};
    mutable bool broadphase_dirty_{true};
    mutable float broadphase_margin_{-1};
    // Bumped whenever the engine itself moves a body (integration, position
    // solve) and at the start of every step, i.e. whenever a public field write
    // may have happened. `sync_broadphase`'s O(bodies) snapshot scan is memoised
    // on it, so several callers inside one pose share a single scan.
    mutable std::uint64_t motion_epoch_{0};
    mutable std::uint64_t broadphase_revision_{}, detected_revision_{};
    mutable std::uint64_t synced_motion_{~std::uint64_t(0)};
    // Whether the last scan saw a pair appear or disappear.
    mutable bool broadphase_changed_{true};
    // Shape of the world the current `constraints_` were derived from.
    mutable std::size_t built_body_count_{std::size_t(-1)};
    mutable std::size_t built_joint_count_{std::size_t(-1)};
    mutable bool built_with_filter_{false};
    mutable float built_dt_{-1};
    float speculative_margin(bool both_dynamic = false, bool box_faces = false) const {
        const float base = config_.ccd.enabled ? config_.ccd.tolerance * 2.0f : 0.002f;
        // The two dynamic proxies each contribute one prediction margin.
        // A fixed obstacle contributes no extra prediction distance.
        constexpr float proxy_margin = 0.04f;
        if (config_.single_detect && both_dynamic) return std::max(2 * proxy_margin, base);
        // An extended box face supports a loaded stack before the two corners
        // touch. Curved supports only need the linear position tolerance.
        if (config_.lightweight_substeps || (config_.single_detect && (box_faces || config_.substeps > 1)))
            return std::max(proxy_margin, base);
        return config_.single_detect ? std::max(base, position_slop) : base;
    }
    float fat_margin() const {
        if (config_.broadphase_fat_margin >= 0)
            return config_.broadphase_fat_margin;
        return std::max(0.002f, config_.single_detect ? speculative_margin(true) : speculative_margin());
    }
    static bool pair_allowed(const Body &a, const Body &b) {
        return a.type == BodyType::Dynamic || b.type == BodyType::Dynamic;
    }
    // A moving primitive gains several neighbours as it settles into a pile.
    // Allocate a small row on first use and let broad floors grow normally.
    static void reserve_neighbor_row(std::vector<std::size_t> &list, std::size_t initial = 16) {
        if (!list.capacity()) list.reserve(initial);
    }
    static void insert_sorted(std::vector<std::size_t> &list, std::size_t value) {
        reserve_neighbor_row(list);
        list.insert(std::lower_bound(list.begin(), list.end(), value), value);
    }
    static void erase_sorted(std::vector<std::size_t> &list, std::size_t value) {
        const auto it = std::lower_bound(list.begin(), list.end(), value);
        if (it != list.end() && *it == value)
            list.erase(it);
    }
    // A body is re-filed only when one of the snapshots it was filed under no
    // longer matches. For the common single-shape body this is three float
    // compares and one shape hash, i.e. far cheaper than rebuilding its AABB and
    // re-deriving its candidate pairs.
    //
    // The result is split so the caller can tell mere motion from a real
    // geometry or type change. It is tempting to skip the partner-list refresh
    // for a body whose fat box still covers its tight box (move_proxy then
    // returns false), because the tree's coarse traversal cannot reach a
    // different set of leaves. That is *not* sound here: the final leaf test is
    // `fatten(tight, margin)`, and that predicate is exactly the speculative
    // contact condition used by build_constraints. Two neighbours whose gap is
    // near the margin therefore gain and lose candidates while both fat boxes
    // stand still. Only the tight boxes may drive membership, so any body that
    // moved has to re-derive its list.
    struct EditFlags {
        bool moved{};       // transform no longer matches the filed one
        bool geometry{};    // outline, local offset or fixture set changed
        bool type_changed{};// pair_allowed() may now answer differently
        // The sleeping flag is derived state that contact management acts on:
        // is_dynamic() reads it, so `active_constraints_`, island propagation
        // and the velocity solve all change when it flips even though no
        // geometry moved.
        bool activity{};
        bool refile() const { return moved || geometry; }
        bool relist() const { return moved || geometry || type_changed; }
        bool any() const { return refile() || type_changed || activity; }
    };
    mutable std::vector<EditFlags> edit_flags_; // Parallel to edited_bodies_.
    EditFlags classify_edit(std::size_t index) const {
        EditFlags flags;
        const Body &body = *bodies_[index];
        flags.type_changed = body.type != sync_type_[index];
        flags.activity = body.sleeping != (sync_sleeping_[index] != 0);
        flags.moved = body.transform.position != sync_transform_[index].position ||
                      body.transform.angle != sync_transform_[index].angle;
        const auto &snapshot = sync_fixtures_[index];
        if (sync_default_[index] != char(body.use_default_shape)) {
            flags.geometry = true;
            return flags;
        }
        if (body.use_default_shape) {
            // Fast inline check for Circle/Box avoids per-step FNV-1a shape_hash.
            if (const auto *c = std::get_if<Circle>(&body.shape)) {
                flags.geometry = sync_hash_[index] != fast_circle_tag(c->radius);
                return flags;
            }
            if (const auto *bx = std::get_if<Box>(&body.shape)) {
                flags.geometry = sync_hash_[index] != fast_box_tag(bx->half_extents);
                return flags;
            }
            flags.geometry = sync_hash_[index] != body_hash(body);
            if (flags.geometry)
                invalidate_shape_index(body.shape);
            return flags;
        }
        if (snapshot.size() != body.fixtures.size()) {
            flags.geometry = true;
            return flags;
        }
        for (std::size_t k = 0; k < snapshot.size(); ++k) {
            const Fixture &fixture = *body.fixtures[k];
            if (snapshot[k].hash != fixture_hash(fixture) ||
                snapshot[k].local.position != fixture.local.position ||
                snapshot[k].local.angle != fixture.local.angle) {
                invalidate_shape_index(fixture.shape);
                flags.geometry = true;
                return flags;
            }
        }
        return flags;
    }
    // A mesh's spatial index is derived from its triangles and lives in the
    // shape, so a direct write to those triangles cannot be seen from inside the
    // shape. It is seen from here instead: the same comparison that notices an
    // edited outline -- a hash that no longer matches the snapshot taken at the
    // end of the previous step -- is what drops the index, so the rebuild
    // happens before the edit can be queried. This is the same "noticed on the
    // next step" cost as every other direct write.
    static void invalidate_shape_index(const Shape &shape) {
        if (const auto *mesh = std::get_if<Mesh>(&shape))
            mesh->invalidate_acceleration();
    }
    void snapshot_body(std::size_t index) const {
        const Body &body = *bodies_[index];
        sync_transform_[index] = body.transform;
        sync_type_[index] = body.type;
        sync_sleeping_[index] = char(body.sleeping);
        sync_default_[index] = char(body.use_default_shape);
        sync_hash_[index] = body.use_default_shape ? fast_shape_tag(body) : 0;
        auto &snapshot = sync_fixtures_[index];
        if (body.use_default_shape) {
            if (snapshot.empty())
                snapshot.emplace_back();
            snapshot.resize(1);
            snapshot[0] = state_of(body, sync_hash_[index]);
            return;
        }
        snapshot.resize(body.fixtures.size());
        for (std::size_t k = 0; k < body.fixtures.size(); ++k)
            snapshot[k] = state_of(body, *body.fixtures[k], fixture_hash(*body.fixtures[k]));
    }
    void proxy_geometry(std::size_t index, const Proxy &proxy, const Shape *&shape,
                        Transform &transform) const {
        const Body &body = *bodies_[index];
        if (proxy.fixture == kNoFixture) {
            shape = &body.shape;
            transform = body.transform;
            return;
        }
        const Fixture &fixture = *body.fixtures[proxy.fixture];
        shape = &fixture.shape;
        transform = fixture_transform(fixture);
    }
    AABB union_bounds(std::size_t index, float margin) const {
        AABB result{};
        bool first = true;
        for (std::uint32_t p = body_first_proxy_[index]; p != kNoFixture; p = proxies_[p].next) {
            const AABB &tight = proxies_[p].tight;
            result = first ? tight : merged(result, tight);
            first = false;
        }
        if (first) {
            // No geometry at all: a degenerate box at the body origin, which is
            // what the previous per-body union returned as well.
            const Vec2 position = bodies_[index]->transform.position;
            return {position, position};
        }
        return fatten(result, margin);
    }
    void create_body_proxies(std::size_t index, float margin) const {
        const Body &body = *bodies_[index];
        body_first_proxy_[index] = kNoFixture;
        auto make = [&](const Shape &shape, const Transform &t, std::uint32_t fixture) {
            Proxy proxy;
            proxy.tight = compute_aabb(shape, t);
            proxy.body = std::uint32_t(index);
            proxy.fixture = fixture;
            proxy.next = body_first_proxy_[index];
            proxy.node = tree_.create_proxy(proxy.tight, std::uint32_t(proxies_.size()), margin);
            body_first_proxy_[index] = std::uint32_t(proxies_.size());
            proxies_.push_back(proxy);
        };
        if (body.use_default_shape)
            make(body.shape, body.transform, kNoFixture);
        else
            for (std::size_t k = 0; k < body.fixtures.size(); ++k)
                make(body.fixtures[k]->shape, fixture_transform(*body.fixtures[k]),
                     std::uint32_t(k));
        snapshot_body(index);
        body_bounds_[index] = union_bounds(index, margin);
        body_radius_[index] = compute_body_radius(index);
    }
    // Re-file the proxies of one edited body. `move_proxy` keeps the fat box
    // when the tight box still fits inside it, so a slowly moving body is not
    // re-inserted every step. Returns true when at least one proxy was.
    bool refresh_body_proxies(std::size_t index, float margin, bool geometry_changed) const {
        bool refiled = false;
        for (std::uint32_t p = body_first_proxy_[index]; p != kNoFixture; p = proxies_[p].next) {
            Proxy &proxy = proxies_[p];
            const Shape *shape = nullptr;
            Transform transform{};
            proxy_geometry(index, proxy, shape, transform);
            const AABB tight = compute_aabb(*shape, transform);
            const Vec2 displacement =
                (tight.min + tight.max) * 0.5f - (proxy.tight.min + proxy.tight.max) * 0.5f;
            proxy.tight = tight;
            refiled |= tree_.move_proxy(proxy.node, tight, displacement, margin);
        }
        // classify_edit already checked the outline and local fixture offsets.
        // A pose change alone leaves that geometry snapshot valid.
        if (geometry_changed)
            snapshot_body(index);
        else
            sync_transform_[index] = bodies_[index]->transform;
        body_bounds_[index] = union_bounds(index, margin);
        body_radius_[index] = compute_body_radius(index);
        return refiled;
    }
    bool proxies_overlap(std::size_t a, std::size_t b, float margin) const {
        if (!body_bounds_[a].overlaps(body_bounds_[b]))
            return false;
        // For a single default fixture the padded union is the proxy itself.
        if (sync_default_[a] && sync_default_[b])
            return true;
        for (std::uint32_t p = body_first_proxy_[a]; p != kNoFixture; p = proxies_[p].next) {
            const AABB box = fatten(proxies_[p].tight, margin);
            for (std::uint32_t q = body_first_proxy_[b]; q != kNoFixture; q = proxies_[q].next)
                if (box.overlaps(fatten(proxies_[q].tight, margin)))
                    return true;
        }
        return false;
    }
    // Re-derive one body's candidate partners and update the persistent pair set
    // by the difference. Only partner changes touch the pair lists, so a body
    // that keeps the same neighbours costs one tree query and one pass over the
    // two small lists.
    //
    // The difference used to be `std::sort(fresh)` followed by two
    // `std::set_difference` passes. The tree hands partners back in arbitrary
    // order and the stamp above has already made `fresh` duplicate-free, so the
    // sort existed only to feed set_difference. Membership is now decided by two
    // O(1) stamp probes and the body's own list keeps its existing sorted order,
    // patched by the handful of insertions and erasures that actually happened.
    // Update symmetric fat-box adjacency for body `index`. Called only when
    // `index`'s proxy was created, removed, re-filed in `tree_`, or flipped type.
    void refresh_fat_neighbors(std::size_t index) const {
        const std::size_t body_count = bodies_.size();
        if (fat_neighbors_.size() != body_count)
            fat_neighbors_.resize(body_count);
        if (pair_stamp_.size() != body_count)
            pair_stamp_.assign(body_count, 0);
        if (member_stamp_.size() != body_count)
            member_stamp_.assign(body_count, 0);
        auto &fresh = fresh_neighbors_;
        fresh.clear();
        ++pair_stamp_value_;
        const std::uint32_t fresh_stamp = std::uint32_t(pair_stamp_value_);
        const Body &self = *bodies_[index];
        for (std::uint32_t p = body_first_proxy_[index]; p != kNoFixture; p = proxies_[p].next) {
            tree_.query_fat(tree_.fat_box(proxies_[p].node), [&](std::uint32_t payload) {
                const std::size_t other = proxies_[payload].body;
                if (other == index || pair_stamp_[other] == fresh_stamp)
                    return;
                if (self.type == BodyType::Static && bodies_[other]->type == BodyType::Static)
                    return;
                pair_stamp_[other] = fresh_stamp;
                fresh.push_back(other);
            });
        }
        auto &current = fat_neighbors_[index];
        ++member_stamp_value_;
        const std::uint32_t member_stamp = std::uint32_t(member_stamp_value_);
        for (std::size_t other : current)
            member_stamp_[other] = member_stamp;
        auto &removed = pair_removed_;
        auto &added = pair_added_;
        removed.clear();
        added.clear();
        for (std::size_t other : current)
            if (pair_stamp_[other] != fresh_stamp)
                removed.push_back(other);
        for (std::size_t other : fresh)
            if (member_stamp_[other] != member_stamp)
                added.push_back(other);
        for (std::size_t other : removed)
            erase_sorted(fat_neighbors_[other], index);
        for (std::size_t other : added) {
            reserve_neighbor_row(fat_neighbors_[other], bodies_[other]->type == BodyType::Static ? 64 : 32);
            insert_sorted(fat_neighbors_[other], index);
        }
        for (std::size_t other : removed)
            erase_sorted(current, other);
        if (!added.empty()) reserve_neighbor_row(current, self.type == BodyType::Static ? 64 : 32);
        for (std::size_t other : added)
            insert_sorted(current, other);
    }
    bool refresh_pairs(std::size_t index, float margin) const {
        const std::size_t body_count = bodies_.size();
        auto &current = neighbors_[index];
        if (config_.enable_broadphase && index < fat_neighbors_.size() &&
            fat_neighbors_[index].empty() && current.empty())
            return false;
        // Both candidate sources are already sorted and unique. In a moving
        // pile most lists are unchanged; avoid stamping both endpoints of
        // every edge or editing either adjacency list in that case.
        auto &fresh = fresh_neighbors_;
        fresh.clear();
        const Body &self = *bodies_[index];
        auto consider = [&](std::size_t other) {
            if (other != index && pair_allowed(self, *bodies_[other]) &&
                proxies_overlap(index, other, margin))
                fresh.push_back(other);
        };
        if (config_.enable_broadphase) {
            for (auto other : fat_neighbors_[index]) consider(other);
        } else {
            for (std::size_t other = 0; other < body_count; ++other) consider(other);
        }
        if (current == fresh) return false;
        auto old = current.begin(), next = fresh.begin();
        while (old != current.end() || next != fresh.end()) {
            if (next == fresh.end() || (old != current.end() && *old < *next)) {
                erase_sorted(neighbors_[*old++], index);
                --broadphase_candidate_count_;
            } else if (old == current.end() || *next < *old) {
                insert_sorted(neighbors_[*next++], index);
                ++broadphase_candidate_count_;
            } else {
                ++old;
                ++next;
            }
        }
        if (!fresh.empty()) reserve_neighbor_row(current);
        current.assign(fresh.begin(), fresh.end());
        return true;
    }
    void rebuild_broadphase(float margin) const {
        tree_.reset();
        proxies_.clear();
        const std::size_t count = bodies_.size();
        body_first_proxy_.assign(count, kNoFixture);
        sync_transform_.resize(count);
        sync_type_.resize(count);
        sync_hash_.resize(count);
        sync_default_.assign(count, 0);
        sync_sleeping_.assign(count, 0);
        sync_fixtures_.resize(count);
        body_bounds_.assign(count, AABB{});
        body_radius_.assign(count, -1.0f);
        pair_stamp_.assign(count, 0);
        pair_stamp_value_ = 0;
        member_stamp_.assign(count, 0);
        member_stamp_value_ = 0;
        query_stamp_.assign(count, 0);
        query_stamp_value_ = 0;
        neighbors_.resize(count);
        for (auto &list : neighbors_)
            list.clear();
        fat_neighbors_.resize(count);
        for (auto &list : fat_neighbors_)
            list.clear();
        broadphase_candidate_count_ = 0;
        proxies_.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            create_body_proxies(i, margin);
        if (config_.enable_broadphase)
            for (std::size_t i = 0; i < count; ++i)
                refresh_fat_neighbors(i);
        for (std::size_t i = 0; i < count; ++i)
            refresh_pairs(i, margin);
        broadphase_dirty_ = false;
        obstacles_dirty_ = true;
        static_bvh_dirty_ = true;
        nonstatic_slots_.clear();
        static_event_body_count_ = 0;
        all_bodies_static_ = count > 0;
        for (std::size_t i = 0; i < count; ++i) {
            if (bodies_[i]->type != BodyType::Static) {
                nonstatic_slots_.push_back(static_cast<std::uint32_t>(i));
                all_bodies_static_ = false;
            } else if (!bodies_[i]->use_default_shape || bodies_[i]->trigger) {
                ++static_event_body_count_;
            }
        }
        nonstatic_slots_valid_ = true;
        edit_registry_covers_sync_ = false;
        obstacle_dirty_slots_.clear();
        engine_mutations_.clear();
    }
    void ensure_static_bvh() const {
        if (!static_bvh_dirty_)
            return;
        std::vector<StaticBvh2D::Leaf> leaves;
        leaves.reserve(proxies_.size());
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &body = *bodies_[i];
            if (body.type != BodyType::Static)
                continue;
            if (body.use_default_shape) {
                const AABB box = compute_aabb(body.shape, body.transform);
                leaves.push_back({box, (box.min + box.max) * 0.5f, static_cast<std::uint32_t>(i), kNoFixture});
            } else {
                for (std::size_t k = 0; k < body.fixtures.size(); ++k) {
                    const AABB box = compute_aabb(body.fixtures[k]->shape, fixture_transform(*body.fixtures[k]));
                    leaves.push_back({box, (box.min + box.max) * 0.5f, static_cast<std::uint32_t>(i),
                                      static_cast<std::uint32_t>(k)});
                }
            }
        }
        static_bvh_.build(std::move(leaves));
        static_bvh_dirty_ = false;
    }
    // Refresh the proxy set to match the current body state. Returns true when
    // the candidate pair set changed, which is the only case in which the
    // constraint set can differ from the previous step.
    bool sync_broadphase(bool force = false) const {
        if (force)
            ++step_statistics_.query_sync_scans;
        const float margin = fat_margin();
        // A changed margin invalidates the padding stored in every fat box.
        if (margin != broadphase_margin_) {
            broadphase_margin_ = margin;
            broadphase_dirty_ = true;
        }
        const std::size_t count = bodies_.size();
        if (broadphase_dirty_ || body_first_proxy_.size() != count) {
            rebuild_broadphase(margin);
            // Everything was re-filed, so no body can be reported as unchanged.
            edited_bodies_.clear();
            edit_flags_.clear();
            // Body slots may have moved as well, so every cached per-body view
            // that is indexed by slot is stale -- the CCD collider lists
            // included, since they hold pointers to Fixtures.
            ccd_view_invalid_ = true;
            synced_motion_ = motion_epoch_;
            ++broadphase_revision_;
            broadphase_changed_ = true;
            return true;
        }
        // The scan below is O(bodies). Nothing moves a body without bumping the
        // motion epoch, so within one pose the answer cannot have changed and a
        // second caller can reuse it instead of walking every body again.
        if (!force && synced_motion_ == motion_epoch_)
            return broadphase_changed_;
        synced_motion_ = motion_epoch_;
        ++broadphase_revision_;
        edited_bodies_.clear();
        edit_flags_.clear();
        auto inspect_slot = [&](std::size_t i) {
            const EditFlags flags = classify_edit(i);
            if (!flags.any())
                return;
            edited_bodies_.push_back(i);
            edit_flags_.push_back(flags);
            sync_sleeping_[i] = char(bodies_[i]->sleeping);
            if (flags.type_changed) {
                obstacles_dirty_ = true;
                dynamic_bodies_dirty_ = true;
                static_bvh_dirty_ = true;
                nonstatic_slots_valid_ = false;
            } else if (bodies_[i]->type != BodyType::Dynamic) {
                obstacle_dirty_slots_.push_back(i);
                if (bodies_[i]->type == BodyType::Static)
                    static_bvh_dirty_ = true;
            }
        };
        if (!config_.track_direct_field_writes) {
            if (external_mutations_) {
                for (std::uint32_t s : external_mutations_->slots)
                    if (s < count)
                        engine_mutations_.mark(s);
            }
            for (std::uint32_t s : engine_mutations_.slots)
                if (s < count)
                    inspect_slot(s);
            engine_mutations_.clear();
        } else if (!force && nonstatic_slots_valid_ && edit_registry_covers_sync_ &&
                   !on_contact && !on_trigger && !on_pre_solve && !on_post_solve &&
                   !contact_filter && !on_joint_break) {
            if (sync_inspect_stamp_.size() != count) {
                sync_inspect_stamp_.assign(count, 0);
                sync_inspect_epoch_ = 0;
            }
            if (++sync_inspect_epoch_ == 0) {
                std::fill(sync_inspect_stamp_.begin(), sync_inspect_stamp_.end(), 0);
                ++sync_inspect_epoch_;
            }
            const std::uint32_t mark = sync_inspect_epoch_;
            for (std::uint32_t s : nonstatic_slots_) {
                if (s < count && sync_inspect_stamp_[s] != mark) {
                    sync_inspect_stamp_[s] = mark;
                    inspect_slot(s);
                }
            }
            for (std::size_t s : dirty_bodies_) {
                if (s < count && sync_inspect_stamp_[s] != mark) {
                    sync_inspect_stamp_[s] = mark;
                    inspect_slot(s);
                }
            }
        } else {
            for (std::size_t i = 0; i < count; ++i)
                inspect_slot(i);
        }
        if (edited_bodies_.empty()) {
            broadphase_changed_ = false;
            return false;
        }
        // Two passes: re-file every edited body first, then re-derive its pairs.
        // A single pass would derive one body's partners from another edited
        // body's stale box.
        for (std::size_t k = 0; k < edited_bodies_.size(); ++k) {
            const std::size_t idx = edited_bodies_[k];
            const auto &flags = edit_flags_[k];
            const bool refiled = flags.refile() && refresh_body_proxies(idx, margin, flags.geometry);
            if (flags.type_changed)
                sync_type_[idx] = bodies_[idx]->type;
            if ((refiled || flags.type_changed) && config_.enable_broadphase)
                refresh_fat_neighbors(idx);
        }
        bool changed = false;
        auto relist_start = detail_clock();
        for (std::size_t k = 0; k < edited_bodies_.size(); ++k)
            if (edit_flags_[k].relist())
                changed |= refresh_pairs(edited_bodies_[k], margin);
        step_statistics_.broadphase_ms += milliseconds(relist_start);
        broadphase_changed_ = changed;
        return changed;
    }
    // Visit the persistent candidate pairs in the same order the old sorted
    // flat list used: ascending i, then ascending j.
    template <class Visitor> void for_each_candidate_pair(Visitor &&visit) const {
        sync_broadphase();
        if (broadphase_candidate_count_ == 0)
            return;
        if (nonstatic_slots_valid_ && nonstatic_slots_.size() * 4 < neighbors_.size()) {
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
            for (const auto &[a, b] : sparse_pairs_)
                visit(a, b);
            return;
        }
        for (std::size_t i = 0; i < neighbors_.size(); ++i)
            for (std::size_t j : neighbors_[i])
                if (j > i)
                    visit(i, j);
    }
    // Position correction needs the static and kinematic obstacles near a body
    // that is being pushed out of an overlap. That set used to be rebuilt and
    // sorted every step, then scanned linearly with an early break, so a scene
    // with thousands of walls, platforms and terrain blocks paid for a box pile
    // that only touches a handful of them.
    //
    // The replacement is a dedicated index holding only the obstacles. It has
    // to be separate from the broad-phase tree: that one also contains every
    // dynamic body, so a query around a stack would walk all of them before
    // reaching the floor. Proxies are created once per obstacle fixture; a
    // static body is therefore free after the first step. Kinematics are
    // re-filed by sync_obstacles() right before the position solve, i.e. after
    // integration has moved them, so an expired bound is never reused.
    struct ObstacleProxy {
        std::uint32_t node{DynamicTree::null_node};
        std::uint32_t next{kNoFixture};
        std::uint32_t body{0};
        AABB tight{};
    };
    mutable DynamicTree obstacle_tree_;
    mutable std::vector<ObstacleProxy> obstacle_proxies_;
    mutable std::vector<std::uint32_t> obstacle_first_proxy_;
    mutable std::vector<Transform> obstacle_transform_;
    mutable std::vector<BodyType> obstacle_types_;
    mutable std::vector<std::vector<FixtureState>> obstacle_fixtures_;
    mutable std::vector<std::size_t> obstacle_stamp_;
    mutable std::size_t obstacle_stamp_value_{0};
    mutable bool obstacles_dirty_{true};
    mutable std::vector<std::size_t> obstacle_dirty_slots_;
    mutable std::vector<std::size_t> obstacle_kinematic_slots_;
    // Obstacle bounds depend only on the outline, its local offset and the body
    // transform, so the broad phase's already-memoised geometry snapshots are
    // enough to tell whether an obstacle has to be re-filed.
    bool obstacle_state_changed(std::size_t index) const {
        const auto &current = sync_fixtures_[index];
        const auto &saved = obstacle_fixtures_[index];
        if (current.size() != saved.size())
            return true;
        for (std::size_t k = 0; k < current.size(); ++k)
            if (current[k].hash != saved[k].hash ||
                current[k].local.position != saved[k].local.position ||
                current[k].local.angle != saved[k].local.angle)
                return true;
        return false;
    }
    void rebuild_obstacles() const {
        obstacle_tree_.reset();
        obstacle_proxies_.clear();
        obstacle_kinematic_slots_.clear();
        const std::size_t count = bodies_.size();
        obstacle_first_proxy_.assign(count, kNoFixture);
        obstacle_transform_.resize(count);
        obstacle_types_.resize(count);
        obstacle_fixtures_.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            const Body &body = *bodies_[i];
            obstacle_types_[i] = body.type;
            obstacle_transform_[i] = body.transform;
            obstacle_fixtures_[i] = sync_fixtures_[i];
            obstacle_first_proxy_[i] = kNoFixture;
            if (body.type == BodyType::Dynamic)
                continue;
            if (body.type == BodyType::Kinematic)
                obstacle_kinematic_slots_.push_back(i);
            auto make = [&](const Shape &shape, const Transform &t) {
                ObstacleProxy proxy;
                proxy.tight = compute_aabb(shape, t);
                proxy.body = std::uint32_t(i);
                proxy.next = obstacle_first_proxy_[i];
                proxy.node = obstacle_tree_.create_proxy(
                    proxy.tight, std::uint32_t(obstacle_proxies_.size()), 0.0f);
                obstacle_first_proxy_[i] = std::uint32_t(obstacle_proxies_.size());
                obstacle_proxies_.push_back(proxy);
            };
            if (body.use_default_shape)
                make(body.shape, body.transform);
            else
                for (const auto &fixture : body.fixtures)
                    make(fixture->shape, fixture_transform(*fixture));
        }
    }
    void refresh_obstacle_body(std::size_t index) const {
        const Body &body = *bodies_[index];
        const bool was_obstacle = obstacle_types_[index] != BodyType::Dynamic;
        obstacle_types_[index] = body.type;
        obstacle_transform_[index] = body.transform;
        obstacle_fixtures_[index] = sync_fixtures_[index];
        if (!was_obstacle)
            return;
        auto refresh = [&](std::uint32_t p, const Shape &shape, const Transform &t) {
            ObstacleProxy &proxy = obstacle_proxies_[p];
            const AABB tight = compute_aabb(shape, t);
            const Vec2 displacement =
                (tight.min + tight.max) * 0.5f - (proxy.tight.min + proxy.tight.max) * 0.5f;
            proxy.tight = tight;
            obstacle_tree_.move_proxy(proxy.node, tight, displacement, 0.0f);
        };
        std::uint32_t p = obstacle_first_proxy_[index];
        if (body.use_default_shape) {
            if (p != kNoFixture)
                refresh(p, body.shape, body.transform);
            return;
        }
        for (const auto &fixture : body.fixtures) {
            refresh(p, fixture->shape, fixture_transform(*fixture));
            p = obstacle_proxies_[p].next;
        }
    }
    // Bring the obstacle index up to the current transforms. Runs once per step,
    // after integration and before position solving, so a kinematic platform is
    // filed at the pose the position solver actually sees.
    void sync_obstacles(bool post_integration = false) const {
        const std::size_t count = bodies_.size();
        if (obstacles_dirty_ || obstacle_types_.size() != count) {
            rebuild_obstacles();
            obstacles_dirty_ = false;
            obstacle_dirty_slots_.clear();
            return;
        }
        if (post_integration || synced_motion_ == motion_epoch_) {
            for (std::size_t i : obstacle_dirty_slots_) {
                if (i >= count)
                    continue;
                if (obstacle_types_[i] != bodies_[i]->type) {
                    rebuild_obstacles();
                    obstacles_dirty_ = false;
                    obstacle_dirty_slots_.clear();
                    return;
                }
                if (obstacle_types_[i] == BodyType::Dynamic)
                    continue;
                if (same_transform(bodies_[i]->transform, obstacle_transform_[i]) &&
                    !obstacle_state_changed(i))
                    continue;
                refresh_obstacle_body(i);
            }
            obstacle_dirty_slots_.clear();
            if (post_integration) {
                for (std::size_t i : obstacle_kinematic_slots_) {
                    if (i >= count) continue;
                    if (same_transform(bodies_[i]->transform, obstacle_transform_[i]) &&
                        !obstacle_state_changed(i))
                        continue;
                    refresh_obstacle_body(i);
                }
            }
            return;
        }
        bool structural = false;
        for (std::size_t i = 0; i < count; ++i)
            if (obstacle_types_[i] != bodies_[i]->type) {
                structural = true;
                break;
            }
        if (structural) {
            rebuild_obstacles();
            obstacles_dirty_ = false;
            obstacle_dirty_slots_.clear();
            return;
        }
        for (std::size_t i = 0; i < count; ++i) {
            if (obstacle_types_[i] == BodyType::Dynamic)
                continue;
            if (same_transform(bodies_[i]->transform, obstacle_transform_[i]) &&
                !obstacle_state_changed(i))
                continue;
            refresh_obstacle_body(i);
        }
        obstacle_dirty_slots_.clear();
    }
    // Visit every non-dynamic body whose fixture bounds can overlap `area`.
    // Candidates are confirmed exactly by the narrow phase below; the index only
    // replaces the linear scan over the whole world.
    template <class Visitor> void for_each_obstacle(const AABB &area, Visitor &&visit) {
        ++obstacle_stamp_value_;
        const std::size_t stamp = obstacle_stamp_value_;
        if (obstacle_stamp_.size() != bodies_.size())
            obstacle_stamp_.assign(bodies_.size(), 0);
        obstacle_tree_.query(area, 0.0f, [&](std::uint32_t payload) {
            const std::size_t index = obstacle_proxies_[payload].body;
            if (index >= bodies_.size() || obstacle_stamp_[index] == stamp)
                return; // one body can own several fixture proxies
            obstacle_stamp_[index] = stamp;
            visit(*bodies_[index]);
        });
    }
    // Whether any static or kinematic obstacle overlaps `area`. Stops at the
    // first hit instead of materialising the candidate list.
    bool obstacle_near(const AABB &area, const Body *ignore) const {
        bool found = false;
        obstacle_tree_.query_any(area, 0.0f, [&](std::uint32_t payload) {
            if (ignore && obstacle_proxies_[payload].body == ignore->slot) return true;
            found = true;
            return false;
        });
        return found;
    }
    Body &add_body(BodyPtr body) {
        require_unlocked();
        const std::size_t index = bodies_.size();
        Body &ref = *body;
        ref.slot = std::uint32_t(index);
        if (!external_mutations_)
            external_mutations_ = std::make_unique<MutationLog>();
        ref.mutation_log_ = external_mutations_.get();
        bodies_.push_back(std::move(body));
        dynamic_bodies_dirty_ = true;
        if (ref.type == BodyType::Static) {
            static_bvh_dirty_ = true;
            if (!ref.use_default_shape || ref.trigger)
                ++static_event_body_count_;
        } else {
            all_bodies_static_ = false;
            if (nonstatic_slots_valid_)
                nonstatic_slots_.push_back(static_cast<std::uint32_t>(index));
        }
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
        if (!world_identity_)
            world_identity_ = std::make_unique<std::uint64_t>(next_world_identity_.fetch_add(1));
        if (static_cast<std::uint32_t>(++generation_counter_) == 0u)
            ++generation_counter_;
        if (free_identities_.empty()) {
            ref.identity_slot = std::uint32_t(identities_.size());
            identities_.push_back({&ref, generation_counter_});
        } else {
            ref.identity_slot = free_identities_.back();
            free_identities_.pop_back();
            identities_[ref.identity_slot] = {&ref, generation_counter_};
        }
        // Appending needs an entry in every per-slot view, but only this body's
        // proxies and candidate list have to be derived: a world that creates
        // and destroys bodies pays for what it added, not for what exists.
        if (broadphase_dirty_ || body_first_proxy_.size() != index) {
            broadphase_dirty_ = true; // Nothing filed yet; the first scan builds all of it.
            return ref;
        }
        grow_slots(index + 1);
        const float margin = fat_margin();
        create_body_proxies(index, margin);
        if (config_.enable_broadphase)
            refresh_fat_neighbors(index);
        refresh_pairs(index, margin);
        return ref;
    }
