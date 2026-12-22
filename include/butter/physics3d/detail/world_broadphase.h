#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL


struct Identity {
    Body *body{nullptr};
    std::uint64_t generation{1};
};

// Flat hot-loop solver body: precomputes world inverse inertia tensor (symmetric 6 floats).
struct SolverBody {
    float vx{0}, vy{0}, vz{0};
    float wx{0}, wy{0}, wz{0};
    float inv_mass{0};
    Vec3 linear_inv_mass{};
    float i00{0}, i01{0}, i02{0}, i11{0}, i12{0}, i22{0};
};

// Internal pose cache. Public Body queries remain const and independently callable.
struct InertiaStamp {
    Quat rotation{};
    Mat3 local{}, world{};
    std::uint32_t version{};
    std::uint8_t locks{};
    bool valid{};
};
std::vector<InertiaStamp> inertia_stamps_;

Mat3 cached_inverse_inertia(const Body &b) {
    if (b.type != BodyType::Dynamic || b.inverse_mass <= 0 || b.fixed_rotation)
        return Mat3::zero();
    if (inertia_stamps_.size() < bodies_.size()) inertia_stamps_.resize(bodies_.size());
    auto &stamp = inertia_stamps_[b.slot];
    bool same = stamp.valid && stamp.version == b.geometry_version &&
                stamp.locks == b.angular_lock_mask && same_quat(stamp.rotation, b.transform.rotation);
    for (int row = 0; same && row < 3; ++row)
        same = std::equal(stamp.local.m[row], stamp.local.m[row] + 3, b.inverse_inertia.m[row]);
    if (!same) {
        stamp.world = b.world_inverse_inertia_tensor();
        stamp.local = b.inverse_inertia;
        stamp.rotation = b.transform.rotation;
        stamp.locks = b.angular_lock_mask;
        stamp.version = b.geometry_version;
        stamp.valid = true;
        ++step_statistics_.inertia_updates;
    }
    return stamp.world;
}

struct Proxy {
    std::uint32_t body{0};
    std::uint32_t fixture_index{0xffffffffu}; // 0xffffffffu = default shape
    std::uint32_t tree_id{DynamicTree::kNull};
    std::uint32_t next{0xffffffffu};
    AABB bounds{};
};

struct Constraint {
    float impulse_dt{};
    ContactKey key{};
    std::uint32_t body_a{0};
    std::uint32_t body_b{0};
    Body *a{nullptr};
    Body *b{nullptr};
    Fixture *fixture_a{nullptr};
    Fixture *fixture_b{nullptr};
    Vec3 normal{0.0f, 1.0f, 0.0f};
    Vec3 tangent1{1.0f, 0.0f, 0.0f};
    Vec3 tangent2{0.0f, 0.0f, 1.0f};
    float friction{0.5f};
    float restitution{0.0f};
    float restitution_threshold{1.0f};
    int count{0};
    std::size_t point_begin{0};
    bool active{true};
    bool sphere_sphere{false};
};

struct SolverIsland {
    std::span<std::uint32_t> bodies;
    std::span<std::size_t> constraints, joints;
    std::vector<ContactPacket3D> packets;
    std::vector<std::uint8_t> scheduled;
    bool packets_valid{false};
    std::size_t color_builds{0};
    double color_build_ms{0.0};
};

static constexpr std::uint32_t kNoFixture = 0xffffffffu;

// Trigger keys preserve the owner direction across edge events and slot remapping.
static std::uint64_t trigger_key(std::size_t trigger, std::size_t other) {
    return (static_cast<std::uint64_t>(trigger) << 32) | static_cast<std::uint32_t>(other);
}

static std::pair<std::size_t, std::size_t> unpack_key(std::uint64_t key) {
    return {static_cast<std::size_t>(key >> 32), static_cast<std::size_t>(key & 0xffffffffull)};
}

static void insert_sorted(std::vector<std::size_t> &list, std::size_t value) {
    const auto it = std::lower_bound(list.begin(), list.end(), value);
    if (it == list.end() || *it != value)
        list.insert(it, value);
}

static void erase_sorted(std::vector<std::size_t> &list, std::size_t value) {
    const auto it = std::lower_bound(list.begin(), list.end(), value);
    if (it != list.end() && *it == value)
        list.erase(it);
}

template <class T>
static void move_slot(std::vector<T> &v, std::size_t dst, std::size_t src) {
    if (src < v.size()) {
        if (dst != src)
            v[dst] = std::move(v[src]);
        v.pop_back();
    }
}

static std::chrono::steady_clock::time_point detail_clock() {
    return std::chrono::steady_clock::now();
}

static double milliseconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

void require_unlocked() const {
    if (locked_)
        throw std::logic_error("World is locked during step/callback execution");
}

float broadphase_margin() const {
    if (config_.broadphase_fat_margin >= 0.0f)
        return config_.broadphase_fat_margin;
    return std::max(0.05f, config_.ccd.linear_slop * 10.0f);
}

std::uint64_t cached_shape_hash(const Body &b) const {
    if (b.shape_hash_epoch != hash_epoch_) {
        b.shape_hash_cache = shape_hash(b.shape);
        b.shape_hash_epoch = hash_epoch_;
    }
    return b.shape_hash_cache;
}

std::uint64_t cached_shape_hash(const Fixture &f) const {
    if (f.shape_hash_epoch != hash_epoch_) {
        f.shape_hash_cache = shape_hash(f.shape);
        f.shape_hash_epoch = hash_epoch_;
    }
    return f.shape_hash_cache;
}

static std::uint64_t fast_primitive_tag(const Shape &s) noexcept {
    if (const auto *sp = std::get_if<Sphere>(&s)) {
        return (1ull << 62) | static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(sp->radius));
    }
    if (const auto *bx = std::get_if<Box>(&s)) {
        const std::uint64_t x = std::bit_cast<std::uint32_t>(bx->half_extents.x);
        const std::uint64_t y = std::bit_cast<std::uint32_t>(bx->half_extents.y);
        const std::uint64_t z = std::bit_cast<std::uint32_t>(bx->half_extents.z);
        return (2ull << 62) ^ (x * 0x9e3779b185ebca87ull) ^
               (y * 0xc2b2ae3d27d4eb4full) ^ (z * 0x165667b19e3779f9ull);
    }
    if (const auto *cp = std::get_if<Capsule>(&s)) {
        const std::uint64_t r = std::bit_cast<std::uint32_t>(cp->radius);
        const std::uint64_t h = std::bit_cast<std::uint32_t>(cp->half_length);
        return (3ull << 62) | ((r << 30) ^ h);
    }
    return 0ull;
}

std::uint64_t body_geometry_hash(const Body &b, bool cached = false) const {
    if (b.use_default_shape) {
        if (const std::uint64_t tag = fast_primitive_tag(b.shape); tag != 0ull)
            return tag ^ (static_cast<std::uint64_t>(b.geometry_version) * 0x9e3779b97f4a7c15ull);
        const std::uint64_t h = hash_combine_u64(1u, b.geometry_version);
        return hash_combine_u64(h, cached ? cached_shape_hash(b) : shape_hash(b.shape));
    }
    std::uint64_t h = hash_combine_u64(2u, b.geometry_version);
    h = hash_combine_u64(h, b.fixtures.size());
    for (const auto &f : b.fixtures) {
        if (!f) continue;
        h = hash_combine_u64(h, f->geometry_version);
        h = hash_combine_u64(h, cached ? cached_shape_hash(*f) : shape_hash(f->shape));
        h = hash_float(h, f->local.position.x);
        h = hash_float(h, f->local.position.y);
        h = hash_float(h, f->local.position.z);
        h = hash_float(h, f->local.rotation.w);
        h = hash_float(h, f->local.rotation.x);
        h = hash_float(h, f->local.rotation.y);
        h = hash_float(h, f->local.rotation.z);
    }
    return h;
}

void refresh_joint_filter() {
    joint_filter_changed_ = false;
    if (!joint_filter_dirty_)
        return;
    joint_filter_dirty_ = false;
    joint_filter_changed_ = true;
    joint_no_collide_pairs_.clear();
    for (const auto &j : joints_) {
        if (!j || !j->enabled || j->collide_connected || !j->a || !j->b)
            continue;
        const auto a = reinterpret_cast<std::uintptr_t>(j->a);
        const auto b = reinterpret_cast<std::uintptr_t>(j->b);
        joint_no_collide_pairs_.push_back({std::min(a, b), std::max(a, b)});
    }
    std::sort(joint_no_collide_pairs_.begin(), joint_no_collide_pairs_.end());
    joint_no_collide_pairs_.erase(
        std::unique(joint_no_collide_pairs_.begin(), joint_no_collide_pairs_.end()),
        joint_no_collide_pairs_.end());
}

bool joint_collision_allowed(const Body *a, const Body *b) const {
    if (joint_no_collide_pairs_.empty())
        return true;
    ++step_statistics_.joint_filter_checks;
    const auto pa = reinterpret_cast<std::uintptr_t>(a);
    const auto pb = reinterpret_cast<std::uintptr_t>(b);
    const std::pair<std::uintptr_t, std::uintptr_t> key{std::min(pa, pb), std::max(pa, pb)};
    return !std::binary_search(joint_no_collide_pairs_.begin(), joint_no_collide_pairs_.end(), key);
}

void drop_body_proxies(std::size_t slot) {
    if (slot >= body_first_proxy_.size())
        return;
    std::uint32_t p = body_first_proxy_[slot];
    while (p != kNoFixture) {
        const std::uint32_t next = proxies_[p].next;
        if (proxies_[p].tree_id != DynamicTree::kNull) {
            tree_.destroy_proxy(proxies_[p].tree_id);
            proxies_[p].tree_id = DynamicTree::kNull;
        }
        proxies_[p].next = free_proxy_;
        free_proxy_ = p;
        p = next;
    }
    body_first_proxy_[slot] = kNoFixture;
}

std::uint32_t alloc_proxy() {
    if (free_proxy_ != kNoFixture) {
        const std::uint32_t id = free_proxy_;
        free_proxy_ = proxies_[id].next;
        proxies_[id] = Proxy{};
        return id;
    }
    const std::uint32_t id = static_cast<std::uint32_t>(proxies_.size());
    proxies_.push_back(Proxy{});
    return id;
}

void create_body_proxies(std::size_t slot, float margin) {
    const Body &b = *bodies_[slot];
    AABB combined = AABB::empty();
    float max_r = 0.0f;

    auto add_one = [&](std::uint32_t fix_idx, const Shape &sh, const Transform &wt) {
        const AABB box = compute_aabb(sh, wt);
        if (!valid(box))
            return;
        combined.encapsulate(box);
        max_r = std::max(max_r, bounding_radius(sh));
        const std::uint32_t pid = alloc_proxy();
        proxies_[pid].body = static_cast<std::uint32_t>(slot);
        proxies_[pid].fixture_index = fix_idx;
        proxies_[pid].bounds = box;
        proxies_[pid].tree_id = tree_.create_proxy(box, pid, margin);
        proxies_[pid].next = body_first_proxy_[slot];
        body_first_proxy_[slot] = pid;
    };

    if (b.use_default_shape) {
        add_one(kNoFixture, b.shape, b.transform);
    } else {
        for (std::size_t fi = 0; fi < b.fixtures.size(); ++fi) {
            if (!b.fixtures[fi]) continue;
            add_one(static_cast<std::uint32_t>(fi), b.fixtures[fi]->shape,
                    fixture_transform(*b.fixtures[fi]));
        }
    }
    body_bounds_[slot] = combined;
    body_radius_[slot] = max_r;
}

void refresh_body_neighbors(std::size_t slot) {
    if (slot >= neighbors_.size())
        return;
    // Remove old symmetric links.
    for (std::size_t other : neighbors_[slot]) {
        if (other < neighbors_.size())
            erase_sorted(neighbors_[other], slot);
    }
    broadphase_candidate_count_ -= neighbors_[slot].size();
    neighbors_[slot].clear();

    const Body &self_body = *bodies_[slot];
    const bool self_plain_static = self_body.is_static() && !self_body.trigger && self_body.use_default_shape;
    for (std::uint32_t p = body_first_proxy_[slot]; p != kNoFixture; p = proxies_[p].next) {
        if (proxies_[p].tree_id == DynamicTree::kNull)
            continue;
        const AABB &fat = tree_.fat_bounds(proxies_[p].tree_id);
        tree_.query(fat, [&](std::uint32_t other_pid) {
            const std::size_t other = proxies_[other_pid].body;
            if (other == slot)
                return;
            if (self_plain_static) {
                const Body &ob = *bodies_[other];
                if (ob.is_static() && !ob.trigger && ob.use_default_shape)
                    return;
            }
            const auto it = std::lower_bound(neighbors_[slot].begin(), neighbors_[slot].end(), other);
            if (it == neighbors_[slot].end() || *it != other) {
                neighbors_[slot].insert(it, other);
                insert_sorted(neighbors_[other], slot);
                ++broadphase_candidate_count_;
            }
        });
    }
}

void reindex_body(Body &body) {
    const std::size_t slot = body.slot;
    if (slot >= bodies_.size() || broadphase_dirty_)
        return;
    drop_body_proxies(slot);
    create_body_proxies(slot, broadphase_margin());
    refresh_body_neighbors(slot);
    sync_transform_[slot] = body.transform;
    if (sync_type_[slot] != body.type) nonstatic_slots_valid_ = false;
    sync_type_[slot] = body.type;
    sync_default_[slot] = body.use_default_shape;
    sync_fixture_count_[slot] = body.fixtures.size();
    if (slot < sync_geom_hash_.size())
        sync_geom_hash_[slot] = body_geometry_hash(body);
}

void rebuild_broadphase() {
    nonstatic_slots_.clear();
    tree_.clear();
    proxies_.clear();
    free_proxy_ = kNoFixture;
    const std::size_t n = bodies_.size();
    moved_bodies_.reserve(n);
    body_first_proxy_.assign(n, kNoFixture);
    body_bounds_.assign(n, AABB::empty());
    body_radius_.assign(n, 0.0f);
    neighbors_.assign(n, {});
    sync_transform_.resize(n);
    sync_type_.resize(n);
    sync_default_.resize(n);
    sync_fixture_count_.resize(n);
    sync_geom_hash_.resize(n);
    broadphase_candidate_count_ = 0;

    const float margin = broadphase_margin();
    static_trigger_count_ = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Body &b = *bodies_[i];
        if (!b.is_static()) {
            nonstatic_slots_.push_back(i);
        } else if (b.trigger || !b.use_default_shape) {
            ++static_trigger_count_;
        }
        create_body_proxies(i, margin);
        sync_transform_[i] = b.transform;
        sync_type_[i] = b.type;
        sync_default_[i] = b.use_default_shape;
        sync_fixture_count_[i] = b.fixtures.size();
        sync_geom_hash_[i] = body_geometry_hash(b);
    }
    auto query_neighbors_for = [&](std::size_t i, bool only_greater) {
        const Body &bi = *bodies_[i];
        const bool i_plain_static = bi.is_static() && !bi.trigger && bi.use_default_shape;
        for (std::uint32_t p = body_first_proxy_[i]; p != kNoFixture; p = proxies_[p].next) {
            if (proxies_[p].tree_id == DynamicTree::kNull)
                continue;
            const AABB &fat = tree_.fat_bounds(proxies_[p].tree_id);
            tree_.query(fat, [&](std::uint32_t other_pid) {
                const std::size_t other = proxies_[other_pid].body;
                if (other == i || (only_greater && other <= i))
                    return;
                if (i_plain_static) {
                    const Body &bo = *bodies_[other];
                    if (bo.is_static() && !bo.trigger && bo.use_default_shape)
                        return;
                }
                const auto it = std::lower_bound(neighbors_[i].begin(), neighbors_[i].end(), other);
                if (it == neighbors_[i].end() || *it != other) {
                    neighbors_[i].insert(it, other);
                    insert_sorted(neighbors_[other], i);
                    ++broadphase_candidate_count_;
                }
            });
        }
    };
    if (static_trigger_count_ == 0) {
        for (std::size_t i : nonstatic_slots_)
            query_neighbors_for(i, false);
    } else {
        for (std::size_t i = 0; i < n; ++i)
            query_neighbors_for(i, true);
    }
    nonstatic_slots_valid_ = true;
    edit_registry_covers_sync_ = false;
    broadphase_dirty_ = false;
    broadphase_synced_margin_ = margin;
}

void sync_broadphase(bool for_query = false) const {
    auto &self = const_cast<World &>(*this);
    const auto t0 = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};
    if (for_query)
        ++self.step_statistics_.query_sync_scans;

    const float margin = broadphase_margin();
    if (self.broadphase_dirty_ || margin != self.broadphase_synced_margin_ ||
        self.body_first_proxy_.size() != self.bodies_.size()) {
        self.rebuild_broadphase();
        if (config_.detailed_profiling)
            self.step_statistics_.broadphase_ms += milliseconds(t0);
        return;
    }

    self.moved_bodies_.clear();
    const std::size_t n = self.bodies_.size();
    // In setter-only mode a static body cannot move between syncs unless
    // the mutation log names it. A type change invalidates the slot list.
    const bool sparse = !config_.track_direct_field_writes && self.nonstatic_slots_valid_ &&
                        !on_pre_solve && !contact_filter && !on_trigger && !on_contact && !on_post_solve;
    auto sync_slot = [&](std::size_t i) {
        const Body &b = *self.bodies_[i];
        if (b.type != self.sync_type_[i]) self.nonstatic_slots_valid_ = false;
        const std::uint64_t ghash = self.body_geometry_hash(b, !for_query && !config_.track_direct_field_writes && !on_pre_solve && !contact_filter);
        const bool struct_changed = (b.type != self.sync_type_[i]) ||
                                    (b.use_default_shape != self.sync_default_[i]) ||
                                    (b.fixtures.size() != self.sync_fixture_count_[i]) ||
                                    (i >= self.sync_geom_hash_.size() || ghash != self.sync_geom_hash_[i]);
        const bool moved = !same_transform(b.transform, self.sync_transform_[i]);
        if (!struct_changed && !moved)
            return;

        const Vec3 disp = b.transform.position - self.sync_transform_[i].position;
        self.sync_transform_[i] = b.transform;
        self.sync_type_[i] = b.type;
        self.sync_default_[i] = b.use_default_shape;
        self.sync_fixture_count_[i] = b.fixtures.size();
        if (i < self.sync_geom_hash_.size())
            self.sync_geom_hash_[i] = ghash;

        if (struct_changed) {
            self.drop_body_proxies(i);
            self.create_body_proxies(i, margin);
            self.moved_bodies_.push_back(i);
            return;
        }

        AABB combined = AABB::empty();
        bool tree_moved = false;
        for (std::uint32_t p = self.body_first_proxy_[i]; p != kNoFixture; p = self.proxies_[p].next) {
            const Shape &sh = (self.proxies_[p].fixture_index == kNoFixture)
                                  ? b.shape
                                  : b.fixtures[self.proxies_[p].fixture_index]->shape;
            const Transform wt = (self.proxies_[p].fixture_index == kNoFixture)
                                     ? b.transform
                                     : fixture_transform(*b.fixtures[self.proxies_[p].fixture_index]);
            const AABB box = compute_aabb(sh, wt);
            self.proxies_[p].bounds = box;
            if (valid(box)) {
                combined.encapsulate(box);
                if (self.proxies_[p].tree_id != DynamicTree::kNull) {
                    if (self.tree_.move_proxy(self.proxies_[p].tree_id, box, disp, margin))
                        tree_moved = true;
                }
            }
        }
        self.body_bounds_[i] = combined;
        if (tree_moved)
            self.moved_bodies_.push_back(i);
    };
    if (sparse) {
        self.step_statistics_.broadphase_bodies_checked += self.nonstatic_slots_.size();
        for (auto i : self.nonstatic_slots_) sync_slot(i);
        for (auto i : external_mutations_->slots) {
            if (i < n && self.sync_type_[i] == BodyType::Static) {
                ++self.step_statistics_.broadphase_bodies_checked;
                sync_slot(i);
            }
        }
    } else if (!for_query && self.nonstatic_slots_valid_ && self.edit_registry_covers_sync_ &&
               !on_pre_solve && !contact_filter && !on_trigger && !on_contact && !on_post_solve) {
        if (sync_inspect_stamp_.size() != n) {
            sync_inspect_stamp_.assign(n, 0);
            sync_inspect_epoch_ = 0;
        }
        if (++sync_inspect_epoch_ == 0) {
            std::fill(sync_inspect_stamp_.begin(), sync_inspect_stamp_.end(), 0);
            ++sync_inspect_epoch_;
        }
        const std::uint32_t mark = sync_inspect_epoch_;
        for (auto i : self.nonstatic_slots_) {
            if (i < n && sync_inspect_stamp_[i] != mark) {
                sync_inspect_stamp_[i] = mark;
                ++self.step_statistics_.broadphase_bodies_checked;
                sync_slot(i);
            }
        }
        for (auto i : self.dirty_bodies_) {
            if (i < n && sync_inspect_stamp_[i] != mark) {
                sync_inspect_stamp_[i] = mark;
                ++self.step_statistics_.broadphase_bodies_checked;
                sync_slot(i);
            }
        }
    } else {
        self.step_statistics_.broadphase_bodies_checked += n;
        self.nonstatic_slots_.clear();
        self.static_trigger_count_ = 0;
        for (std::size_t i = 0; i < n; ++i) {
            sync_slot(i);
            const Body &b = *self.bodies_[i];
            if (!b.is_static()) self.nonstatic_slots_.push_back(i);
            else if (b.trigger || !b.use_default_shape) ++self.static_trigger_count_;
        }
        self.nonstatic_slots_valid_ = true;
    }

    for (std::size_t idx : self.moved_bodies_)
        self.refresh_body_neighbors(idx);

    if (config_.detailed_profiling)
        self.step_statistics_.broadphase_ms += milliseconds(t0);
}

void wake_neighbors(Body &body, bool wake_self = true) {
    if (wake_self)
        body.wake();
    const std::size_t slot = body.slot;
    if (slot < neighbors_.size()) {
        for (std::size_t other : neighbors_[slot]) {
            if (other < bodies_.size())
                bodies_[other]->wake();
        }
    }
    for (const auto &j : joints_) {
        if (!j) continue;
        if (j->a == &body && j->b) j->b->wake();
        else if (j->b == &body && j->a) j->a->wake();
    }
    all_sleeping_ = false;
    solver_islands_valid_ = false;
}

static std::uint64_t fast_body_prop_tag(const Body &b) noexcept {
    if (b.use_default_shape) {
        std::uint64_t h = (static_cast<std::uint64_t>(b.collision_group) << 32) |
                          static_cast<std::uint64_t>(b.collision_mask);
        h ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(b.material.friction)) * 0x9e3779b185ebca87ull;
        h ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(b.material.restitution)) * 0xc2b2ae3d27d4eb4full;
        if (b.trigger) h ^= 0x165667b19e3779f9ull;
        return h;
    }
    std::uint64_t h = 0x517cc1b727220a95ull ^ b.fixtures.size();
    for (const auto &f : b.fixtures) {
        if (!f) continue;
        h ^= ((static_cast<std::uint64_t>(f->collision_group) << 32) | f->collision_mask) * 0x9e3779b97f4a7c15ull;
        h ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(f->material.friction)) * 0xc2b2ae3d27d4eb4full;
        h ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(f->material.restitution)) * 0x165667b19e3779f9ull;
        h ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(f->restitution_threshold)) * 0x85ebca77c2b2ae63ull;
        if (f->trigger) h ^= 0x27d4eb2f165667c5ull;
    }
    return h;
}

void invalidate_edited_contacts() {
    dirty_bodies_.clear();
    const std::size_t n = bodies_.size();
    if (!config_.track_direct_field_writes) {
        edit_registry_covers_sync_ = false;
        if (external_mutations_) {
            for (std::uint32_t s : external_mutations_->slots) {
                if (s < n)
                    dirty_bodies_.push_back(s);
            }
        }
        return;
    }
    if (edit_transform_.size() != n || edit_geom_hash_.size() != n || edit_prop_hash_.size() != n) {
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
        edit_transform_.resize(n);
        edit_type_.resize(n);
        edit_geom_ver_.resize(n, 0);
        edit_mat_ver_.resize(n, 0);
        edit_filter_ver_.resize(n, 0);
        edit_geom_hash_.resize(n, 0);
        edit_prop_hash_.resize(n, 0);
        edit_default_.resize(n, true);
        edit_fixture_count_.resize(n, 0);
        for (std::size_t i = 0; i < n; ++i)
            dirty_bodies_.push_back(i);
        return;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (i + 8 < n)
            core::prefetch_read(bodies_[i + 8].get());
        const Body &b = *bodies_[i];
        if (!same_transform(b.transform, edit_transform_[i]) ||
            b.type != edit_type_[i] ||
            b.use_default_shape != edit_default_[i] ||
            b.fixtures.size() != edit_fixture_count_[i] ||
            b.geometry_version != edit_geom_ver_[i] ||
            b.material_version != edit_mat_ver_[i] ||
            b.filter_version != edit_filter_ver_[i] ||
            body_geometry_hash(b, false) != edit_geom_hash_[i] ||
            fast_body_prop_tag(b) != edit_prop_hash_[i]) {
            dirty_bodies_.push_back(i);
        }
    }
}

void capture_edit_state_slot(std::size_t i) {
    const Body &b = *bodies_[i];
    edit_transform_[i] = b.transform;
    edit_type_[i] = b.type;
    edit_geom_ver_[i] = b.geometry_version;
    edit_mat_ver_[i] = b.material_version;
    edit_filter_ver_[i] = b.filter_version;
    edit_geom_hash_[i] = body_geometry_hash(b, false);
    edit_prop_hash_[i] = fast_body_prop_tag(b);
    edit_default_[i] = b.use_default_shape;
    edit_fixture_count_[i] = b.fixtures.size();
}

void capture_edit_state() {
    const std::size_t n = bodies_.size();
    const bool sparse = !edit_states_full_dirty_ && edit_transform_.size() == n &&
                        edit_geom_hash_.size() == n && edit_prop_hash_.size() == n &&
                        nonstatic_slots_valid_ &&
                        !on_pre_solve && !contact_filter && !on_trigger && !on_contact && !on_post_solve;
    if (sparse) {
        for (std::size_t i : nonstatic_slots_)
            if (i < n)
                capture_edit_state_slot(i);
        for (std::size_t i : dirty_bodies_)
            if (i < n)
                capture_edit_state_slot(i);
        for (std::size_t i : moved_bodies_)
            if (i < n)
                capture_edit_state_slot(i);
        edit_registry_covers_sync_ = (!broadphase_dirty_ && body_first_proxy_.size() == n);
        return;
    }
    edit_transform_.resize(n);
    edit_type_.resize(n);
    edit_geom_ver_.resize(n);
    edit_mat_ver_.resize(n);
    edit_filter_ver_.resize(n);
    edit_geom_hash_.resize(n);
    edit_prop_hash_.resize(n);
    edit_default_.resize(n);
    edit_fixture_count_.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        capture_edit_state_slot(i);
    edit_states_full_dirty_ = false;
    edit_registry_covers_sync_ = (!broadphase_dirty_ && body_first_proxy_.size() == n);
}

// ---------------------------------------------------------------------------
// Accelerated 3D Queries (query_aabb, raycast, shape_cast, closest_point, overlap_test)
// ---------------------------------------------------------------------------

std::vector<Body *> query_aabb_impl(const AABB &area, bool sync, const QueryFilter &filter) const {
    std::vector<Body *> result;
    if (!valid(area))
        return result;
    if (sync && config_.enable_broadphase)
        sync_broadphase(true);

    std::vector<std::uint8_t> seen(bodies_.size(), 0);
    auto test_body = [&](std::size_t idx) {
        if (idx >= bodies_.size() || seen[idx])
            return;
        const Body &b = *bodies_[idx];
        if (b.use_default_shape) {
            if (filter && !filter(b, nullptr)) return;
            if (compute_aabb(b.shape, b.transform).overlaps(area)) {
                seen[idx] = 1;
                result.push_back(bodies_[idx].get());
            }
        } else {
            for (const auto &f : b.fixtures) {
                if (!f) continue;
                if (filter && !filter(b, f.get())) continue;
                if (compute_aabb(f->shape, fixture_transform(*f)).overlaps(area)) {
                    seen[idx] = 1;
                    result.push_back(bodies_[idx].get());
                    return;
                }
            }
        }
    };

    if (config_.enable_broadphase) {
        tree_.query(area, [&](std::uint32_t pid) { test_body(proxies_[pid].body); });
    } else {
        for (std::size_t i = 0; i < bodies_.size(); ++i)
            test_body(i);
    }
    return result;
}

std::optional<RaycastHit> raycast_impl(Vec3 origin, Vec3 direction, float distance,
                                       bool sync, const QueryFilter &filter) const {
    const float len = direction.length();
    if (len <= 1.0e-12f || distance <= 0.0f)
        return std::nullopt;
    const Vec3 dir = direction / len;
    if (sync && config_.enable_broadphase)
        sync_broadphase(true);

    std::optional<RaycastHit> best;
    float best_d = distance;

    auto test_proxy = [&](std::size_t bi, std::uint32_t fi) {
        if (bi >= bodies_.size()) return;
        const Body &b = *bodies_[bi];
        if (fi == kNoFixture) {
            if (filter && !filter(b, nullptr)) return;
            if (auto h = ray_shape_unit(origin, dir, best_d, b.shape, b.transform, bi)) {
                if (!best || h->distance < best->distance) {
                    best = h;
                    best_d = h->distance;
                }
            }
        } else if (fi < b.fixtures.size() && b.fixtures[fi]) {
            const Fixture &f = *b.fixtures[fi];
            if (filter && !filter(b, &f)) return;
            if (auto h = ray_shape_unit(origin, dir, best_d, f.shape, fixture_transform(f), bi)) {
                if (!best || h->distance < best->distance) {
                    best = h;
                    best_d = h->distance;
                }
            }
        }
    };

    if (config_.enable_broadphase) {
        tree_.raycast_clipped(origin, dir, best_d, [&](std::uint32_t pid, float) -> float {
            test_proxy(proxies_[pid].body, proxies_[pid].fixture_index);
            return best_d;
        });
    } else {
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &b = *bodies_[i];
            if (b.use_default_shape) {
                test_proxy(i, kNoFixture);
            } else {
                for (std::size_t fi = 0; fi < b.fixtures.size(); ++fi)
                    test_proxy(i, static_cast<std::uint32_t>(fi));
            }
        }
    }
    return best;
}

std::optional<ShapeCastHit> shape_cast_impl(const Shape &shape, Transform start, Vec3 translation,
                                            float max_fraction, const Body *ignore, bool sync,
                                            const QueryFilter &filter) const {
    if (max_fraction <= 0.0f)
        return std::nullopt;
    if (sync && config_.enable_broadphase)
        sync_broadphase(true);

    const AABB a0 = compute_aabb(shape, start);
    const AABB a1 = compute_aabb(shape, {start.position + translation * max_fraction, start.rotation});
    const AABB swept = merged(a0, a1);

    std::optional<ShapeCastHit> best;
    float limit = max_fraction;

    auto test_proxy = [&](std::size_t bi, std::uint32_t fi) {
        if (bi >= bodies_.size()) return;
        const Body &b = *bodies_[bi];
        if (&b == ignore) return;
        const Fixture *fptr = (fi != kNoFixture && fi < b.fixtures.size()) ? b.fixtures[fi].get() : nullptr;
        if (filter && !filter(b, fptr)) return;
        const Shape &tshape = fptr ? fptr->shape : b.shape;
        const Transform tt = fptr ? fixture_transform(*fptr) : b.transform;
        if (auto h = shape_cast_pair(shape, start, translation, limit, tshape, tt, bi)) {
            if (!best || h->fraction < best->fraction) {
                best = h;
                limit = h->fraction;
            }
        }
    };

    if (config_.enable_broadphase) {
        tree_.query(swept, [&](std::uint32_t pid) {
            test_proxy(proxies_[pid].body, proxies_[pid].fixture_index);
        });
    } else {
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &b = *bodies_[i];
            if (b.use_default_shape) test_proxy(i, kNoFixture);
            else for (std::size_t fi = 0; fi < b.fixtures.size(); ++fi)
                test_proxy(i, static_cast<std::uint32_t>(fi));
        }
    }
    return best;
}

std::optional<ClosestPointHit> closest_point_impl(Vec3 point, float max_distance, const Body *ignore,
                                                  bool sync, const QueryFilter &filter) const {
    if (max_distance < 0.0f)
        return std::nullopt;
    if (sync && config_.enable_broadphase)
        sync_broadphase(true);

    std::optional<ClosestPointHit> best;
    float best_d = max_distance;

    auto test_proxy = [&](std::size_t bi, std::uint32_t fi) {
        if (bi >= bodies_.size()) return;
        const Body &b = *bodies_[bi];
        if (&b == ignore) return;
        const Fixture *fptr = (fi != kNoFixture && fi < b.fixtures.size()) ? b.fixtures[fi].get() : nullptr;
        if (filter && !filter(b, fptr)) return;
        const Shape &tshape = fptr ? fptr->shape : b.shape;
        const Transform tt = fptr ? fixture_transform(*fptr) : b.transform;
        const ClosestPointHit hit = closest_point_on_shape(point, tshape, tt, bi);
        if (hit.distance <= best_d && (!best || hit.distance < best->distance)) {
            best = hit;
            best_d = hit.distance;
        }
    };

    if (config_.enable_broadphase && std::isfinite(max_distance)) {
        const Vec3 ext{max_distance, max_distance, max_distance};
        tree_.query({point - ext, point + ext}, [&](std::uint32_t pid) {
            test_proxy(proxies_[pid].body, proxies_[pid].fixture_index);
        });
    } else {
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &b = *bodies_[i];
            if (b.use_default_shape) test_proxy(i, kNoFixture);
            else for (std::size_t fi = 0; fi < b.fixtures.size(); ++fi)
                test_proxy(i, static_cast<std::uint32_t>(fi));
        }
    }
    return best;
}

std::vector<Body *> overlap_shape_impl(const Shape &shape, Transform transform, bool sync,
                                       const QueryFilter &filter) const {
    std::vector<Body *> result;
    const AABB area = compute_aabb(shape, transform);
    if (!valid(area))
        return result;
    if (sync && config_.enable_broadphase)
        sync_broadphase(true);

    std::vector<std::uint8_t> seen(bodies_.size(), 0);
    auto test_proxy = [&](std::size_t bi, std::uint32_t fi) {
        if (bi >= bodies_.size() || seen[bi]) return;
        const Body &b = *bodies_[bi];
        const Fixture *fptr = (fi != kNoFixture && fi < b.fixtures.size()) ? b.fixtures[fi].get() : nullptr;
        if (filter && !filter(b, fptr)) return;
        const Shape &tshape = fptr ? fptr->shape : b.shape;
        const Transform tt = fptr ? fixture_transform(*fptr) : b.transform;
        if (collide(shape, transform, tshape, tt).count > 0) {
            seen[bi] = 1;
            result.push_back(bodies_[bi].get());
        }
    };

    if (config_.enable_broadphase) {
        tree_.query(area, [&](std::uint32_t pid) {
            test_proxy(proxies_[pid].body, proxies_[pid].fixture_index);
        });
    } else {
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &b = *bodies_[i];
            if (b.use_default_shape) test_proxy(i, kNoFixture);
            else for (std::size_t fi = 0; fi < b.fixtures.size(); ++fi)
                test_proxy(i, static_cast<std::uint32_t>(fi));
        }
    }
    return result;
}

#endif
