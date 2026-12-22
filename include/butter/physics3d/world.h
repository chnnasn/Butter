#pragma once

#include <span>

#include "butter/core/collision_matrix.h"
#include "butter/core/object_pool.h"
#include "butter/material.h"
#include "butter/physics3d/broadphase.h"
#include "butter/physics3d/ccd.h"
#include "butter/physics3d/detail/body.h"
#include "butter/physics3d/detail/builder.h"
#include "butter/physics3d/detail/contact_cache.h"
#include "butter/physics3d/detail/joints.h"
#include "butter/physics3d/query.h"
#include "butter/physics3d/shapes.h"
#include "butter/physics3d/softness.h"
#include "butter/physics3d/solver_packet.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace butter::physics3d {

class World {
  public:
    static constexpr int kMaxSubsteps = 64;

    struct StepStatistics {
        double ccd_ms{}, detection_ms{}, velocity_ms{}, position_ms{};
        std::size_t constraints{}, warm_started_points{}, position_clamps{};
        double sleeping_ms{}, cache_ms{};
        std::size_t position_corrections{}, projection_candidates{}, projection_sweeps{};
        std::size_t projection_fast_rejections{};
        std::size_t cached_manifolds{}, sleeping_contacts{}, active_constraints{};
        std::size_t awake_bodies{}, sleep_groups{}, moving_groups{}, settling_groups{};
        std::size_t solver_islands{};
        std::size_t stationary_steps{};
        float max_speed{}, max_angular_speed{}, max_penetration{}, max_correction{};
        double pairs_ms{}, narrow_ms{}, assemble_ms{}, events_ms{}, save_ms{};
        double broadphase_ms{};
        std::size_t candidate_pairs{}, fixture_pairs{}, narrow_tests{}, reused_manifolds{};
        std::size_t unchanged_contact_steps{};
        std::size_t refreshed_contact_steps{};
        std::size_t query_sync_scans{}, joint_filter_checks{};
        std::size_t broadphase_bodies_checked{};
        std::size_t solver_island_builds{}, solver_island_reuses{};
        std::size_t simd_packets{};
        std::size_t color_waves{};
        std::size_t translated_manifolds{};
        std::size_t velocity_constraint_visits_saved{};
        std::size_t color_builds{}, color_edges_reused{}, colored_contact_visits{}, mixed_packets{};
        std::size_t toi_refresh_windows{}, detection_passes{};
        double color_build_ms{}, packet_prepare_ms{};
        std::size_t contact_visits{}, iteration_count{};
        std::size_t fast_islands{}, slow_islands{}, promoted_islands{}, demoted_islands{};
        std::size_t fast_island_substeps{}, slow_island_substeps{}, inertia_updates{};
        std::size_t analytic_islands{}, analytic_fallbacks{};
        std::size_t gated_narrow_skips{}, gated_ccd_skips{};
        float max_island_residual{}, max_island_activity{};
        double activity_ms{}, bucket_switch_ms{};
    };

    struct PreSolveContact {
        Body *body_a{};
        Body *body_b{};
        Fixture *fixture_a{};
        Fixture *fixture_b{};
        Vec3 normal{};
        Vec3 point{};
        float separation{0.0f};
        float friction{0.0f};
        float restitution{0.0f};
        bool enabled{true};
    };

    struct PostSolveContact {
        Body *body_a{};
        Body *body_b{};
        Fixture *fixture_a{};
        Fixture *fixture_b{};
        Vec3 normal{};
        float normal_impulse{0.0f};
        float tangent_impulse{0.0f};
    };

    struct Config {
        Vec3 gravity{0.0f, -9.81f, 0.0f};
        int solver_iterations{8};
        float fixed_timestep{1.0f / 60.0f};
        SolverMode solver_mode{SolverMode::Impulse};
        bool enable_broadphase{true};
        float broadphase_fat_margin{-1.0f};
        float max_position_correction{0.2f};
        CcdSettings ccd{};
        int substeps{1};
        bool incremental_contacts{true};
        float contact_stiffness{0.0f};
        bool interleave_joints{false};
        float position_relaxation{0.2f};
        bool detailed_profiling{false};
        bool cache_solver_islands{true};
        bool buffered_velocities{true};
        std::function<void(std::size_t, const std::function<void(std::size_t)> &)> parallel_for;
        float contact_hertz{0.0f};
        float contact_damping_ratio{1.0f};
        bool simd_contacts{false};
        int position_iterations{-1};
        bool track_direct_field_writes{true};
        bool lightweight_substeps{false};
        bool graph_colored_simd{false};
        int relaxation_iterations{0};
        float velocity_tolerance{0.0f};
        bool prioritize_contacts{false};
        bool compact_packet_friction{false};
        bool single_detect{true};

        struct AdaptiveSolverConfig {
            bool enabled{false};
            int fast_substeps{4};
            int slow_substeps{1};
            float promote_score{0.25f};
            float demote_score{0.05f};
            int demote_quiet_frames{12};
            int min_island_contacts{1};
            float impulse_residual_tolerance{0.02f};
            bool analytic_load_warmstart{false};
            int analytic_min_island_size{2};
            int analytic_max_island_size{64};
            float analytic_fallback_residual{0.35f};
            bool motion_gated_detection{false};
            int motion_gate_max_skip_frames{2};
        };
        AdaptiveSolverConfig adaptive{};
        bool render_interpolation{false};

        static Config game_default() {
            Config c;
            c.ccd.bullets_only = true;
            c.adaptive.analytic_load_warmstart = true;
            c.position_iterations = 3;
            c.track_direct_field_writes = false;
            c.render_interpolation = true;
            c.single_detect = true;
            return c;
        }
        static Config high_stability() {
            Config c;
            c.substeps = 4;
            c.solver_iterations = 8;
            c.lightweight_substeps = true;
            c.track_direct_field_writes = false;
            c.render_interpolation = true;
            c.adaptive.enabled = true;
            c.adaptive.fast_substeps = 4;
            c.adaptive.slow_substeps = 1;
            c.adaptive.analytic_load_warmstart = true;
            c.adaptive.motion_gated_detection = true;
            return c;
        }
        static Config high_throughput() {
            Config c = game_default();
            c.simd_contacts = true;
            c.graph_colored_simd = true;
            c.velocity_tolerance = 0.001f;
            return c;
        }
    };

    struct JointBreakEvent {
        DistanceJoint *joint{};
        Body *body_a{};
        Body *body_b{};
        float force{0.0f};
        float torque{0.0f};
    };

    // Callbacks (exact parity with physics2d::World)
    std::function<void(PreSolveContact &)> on_pre_solve;
    std::function<void(const PostSolveContact &)> on_post_solve;
    std::function<bool(const Fixture &, const Fixture &)> contact_filter;
    std::function<void(Fixture &, Fixture &, bool)> on_contact;
    std::function<void(Body &, Body &, bool)> on_trigger;
    std::function<void(const JointBreakEvent &)> on_joint_break;

    core::CollisionMatrix &collision_matrix() noexcept { return collision_matrix_; }
    const core::CollisionMatrix &collision_matrix() const noexcept { return collision_matrix_; }
    void enable_collision_matrix_filter() {
        contact_filter = collision_matrix_.as_contact_filter<Fixture>();
    }

    World() : World(Config{}) {}
    explicit World(const Config &config)
        : config_(config),
          world_identity_(std::make_shared<std::uint64_t>(next_world_identity())),
          external_mutations_(std::make_unique<MutationLog>()) {}

    BodyBuilder create_body() { return BodyBuilder(*this); }

    bool locked() const { return locked_; }
    const Config &config() const { return config_; }
    Config &mutable_config() { return config_; }
    const StepStatistics &step_statistics() const { return step_statistics_; }
    const CcdStatistics &ccd_statistics() const { return ccd_statistics_; }
    double simulation_time() const { return simulation_time_; }
    void set_simulation_time(double t) noexcept { simulation_time_ = t; }
    std::size_t body_count() const { return bodies_.size(); }
    std::size_t joint_count() const { return joints_.size(); }
    template <class Fn> void for_each_body(Fn &&fn) {
        for (auto &b : bodies_) fn(*b);
    }
    template <class Fn> void for_each_body(Fn &&fn) const {
        for (const auto &b : bodies_) fn(*b);
    }
    template <class Fn> void for_each_joint(Fn &&fn) {
        for (auto &j : joints_) if (j) fn(*j);
    }
    template <class Fn> void for_each_joint(Fn &&fn) const {
        for (const auto &j : joints_) if (j) fn(*j);
    }
    struct SnapshotContactPoint {
        Vec3 position{}, local_a{}, local_b{};
        std::uint32_t feature_id{};
        float normal_impulse{}, t1_impulse{}, t2_impulse{};
    };
    struct SnapshotCachedContact {
        std::uint32_t id_a{}, id_b{};
        std::uint64_t gen_a{}, gen_b{};
        std::uint32_t fixture_a{0xffffffffu}, fixture_b{0xffffffffu};
        float impulse_dt{};
        Vec3 normal{0.0f, 1.0f, 0.0f}, tangent1{1.0f, 0.0f, 0.0f}, tangent2{0.0f, 0.0f, 1.0f};
        std::uint8_t count{};
        SnapshotContactPoint points[4]{};
    };
    std::vector<SnapshotCachedContact> export_cached_contacts_for_snapshot() const {
        std::vector<SnapshotCachedContact> out;
        out.reserve(contact_cache_.size());
        std::vector<std::pair<std::uintptr_t, const Body *>> live_bodies;
        live_bodies.reserve(bodies_.size());
        for (const auto &bp : bodies_)
            live_bodies.emplace_back(reinterpret_cast<std::uintptr_t>(bp.get()), bp.get());
        std::sort(live_bodies.begin(), live_bodies.end(),
                  [](const auto &x, const auto &y) { return x.first < y.first; });
        auto find_body = [&](std::uintptr_t ptr) -> const Body * {
            const auto it = std::lower_bound(
                live_bodies.begin(), live_bodies.end(), ptr,
                [](const auto &entry, std::uintptr_t v) { return entry.first < v; });
            return (it != live_bodies.end() && it->first == ptr) ? it->second : nullptr;
        };
        auto find_fixture_idx = [](const Body &body, std::uintptr_t token) -> std::uint32_t {
            if (token == 0)
                return 0xffffffffu;
            for (std::size_t k = 0; k < body.fixtures.size(); ++k)
                if (reinterpret_cast<std::uintptr_t>(body.fixtures[k].get()) == token)
                    return static_cast<std::uint32_t>(k);
            return 0xfffffffeu;
        };
        contact_cache_.each([&](const ContactKey &key, const CachedContact &cc) {
            if (cc.count <= 0 || cc.count > 4)
                return;
            const Body *a = find_body(key[0]);
            const Body *b = find_body(key[1]);
            if (!a || !b)
                return;
            const BodyId ida = id(*a);
            const BodyId idb = id(*b);
            if (!ida.valid() || !idb.valid())
                return;
            const std::uint32_t fa = find_fixture_idx(*a, key[2]);
            const std::uint32_t fb = find_fixture_idx(*b, key[3]);
            if (fa == 0xfffffffeu || fb == 0xfffffffeu)
                return;
            SnapshotCachedContact sc{};
            sc.id_a = ida.index;
            sc.gen_a = ida.generation;
            sc.id_b = idb.index;
            sc.gen_b = idb.generation;
            sc.fixture_a = fa;
            sc.fixture_b = fb;
            sc.impulse_dt = cc.impulse_dt;
            sc.normal = cc.normal;
            sc.tangent1 = cc.tangent1;
            sc.tangent2 = cc.tangent2;
            sc.count = static_cast<std::uint8_t>(cc.count);
            for (int k = 0; k < cc.count; ++k) {
                sc.points[k] = {cc.points[k].position, cc.points[k].local_a, cc.points[k].local_b,
                                cc.points[k].feature_id, cc.points[k].normal_impulse,
                                cc.points[k].t1_impulse, cc.points[k].t2_impulse};
            }
            out.push_back(sc);
        });
        std::sort(out.begin(), out.end(), [](const SnapshotCachedContact &x, const SnapshotCachedContact &y) {
            return std::tie(x.id_a, x.gen_a, x.fixture_a, x.id_b, x.gen_b, x.fixture_b) <
                   std::tie(y.id_a, y.gen_a, y.fixture_a, y.id_b, y.gen_b, y.fixture_b);
        });
        return out;
    }
    void import_cached_contacts_for_snapshot(const std::vector<SnapshotCachedContact> &contacts) {
        for (const auto &sc : contacts) {
            Body *a = body_by_identity(sc.id_a, sc.gen_a);
            Body *b = body_by_identity(sc.id_b, sc.gen_b);
            if (!a || !b || sc.count == 0 || sc.count > 4)
                continue;
            Fixture *fa = (sc.fixture_a == 0xffffffffu)
                              ? nullptr
                              : (sc.fixture_a < a->fixtures.size() ? a->fixtures[sc.fixture_a].get() : nullptr);
            Fixture *fb = (sc.fixture_b == 0xffffffffu)
                              ? nullptr
                              : (sc.fixture_b < b->fixtures.size() ? b->fixtures[sc.fixture_b].get() : nullptr);
            if ((sc.fixture_a != 0xffffffffu && !fa) || (sc.fixture_b != 0xffffffffu && !fb))
                continue;
            const ContactKey key{reinterpret_cast<std::uintptr_t>(a), reinterpret_cast<std::uintptr_t>(b),
                                 reinterpret_cast<std::uintptr_t>(fa), reinterpret_cast<std::uintptr_t>(fb)};
            auto &cc = contact_cache_.upsert(key);
            cc = CachedContact{};
            cc.impulse_dt = sc.impulse_dt;
            cc.normal = sc.normal;
            cc.tangent1 = sc.tangent1;
            cc.tangent2 = sc.tangent2;
            cc.count = sc.count;
            cc.last_epoch = motion_epoch_;
            for (int k = 0; k < sc.count; ++k) {
                cc.points[k] = {sc.points[k].position, sc.points[k].local_a, sc.points[k].local_b,
                                sc.points[k].feature_id, sc.points[k].normal_impulse,
                                sc.points[k].t1_impulse, sc.points[k].t2_impulse};
            }
        }
    }
    void invalidate_cached_contacts_for_restore() {
        contact_cache_.clear();
        constraints_.clear();
        active_constraints_.clear();
        points_.clear();
        contacts_stale_ = true;
        broadphase_dirty_ = true;
        solver_islands_valid_ = false;
        all_sleeping_ = false;
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
        contact_stamps_valid_ = false;
    }
    void sync_edit_baseline_after_restore() {
        if (config_.track_direct_field_writes)
            capture_edit_state();
        if (external_mutations_)
            external_mutations_->clear();
        edit_registry_covers_sync_ = false;
    }
    std::size_t broadphase_candidate_count() const { return broadphase_candidate_count_; }

    double total_active_normal_impulse() const {
        double sum = 0.0;
        for (std::size_t ci : active_constraints_) {
            const auto &c = constraints_[ci];
            for (int k = 0; k < c.count; ++k)
                sum += static_cast<double>(points_.hot[c.point_begin + static_cast<std::size_t>(k)].normal_impulse);
        }
        return sum;
    }

    void set_solver_iterations(int iterations) {
        config_.solver_iterations = std::max(1, iterations);
    }

    // -----------------------------------------------------------------------
    // BodyId generational handle (exact parity with physics2d::World::BodyId)
    // -----------------------------------------------------------------------
    struct BodyId {
        std::uint32_t index{0xffffffffu};
        std::uint64_t generation{0};
        std::uint64_t world{0};
        bool valid() const { return index != 0xffffffffu; }
        friend bool operator==(const BodyId &, const BodyId &) = default;
    };

    BodyId id(const Body &body) const {
        if (!world_identity_ || body.identity_slot >= identities_.size() ||
            identities_[body.identity_slot].body != &body)
            return {};
        return {body.identity_slot, identities_[body.identity_slot].generation, *world_identity_};
    }

    Body *body(BodyId handle) {
        return alive(handle) ? identities_[handle.index].body : nullptr;
    }
    const Body *body(BodyId handle) const {
        return alive(handle) ? identities_[handle.index].body : nullptr;
    }
    Body *body_by_identity(std::uint32_t identity_slot) {
        return identity_slot < identities_.size() ? identities_[identity_slot].body : nullptr;
    }
    const Body *body_by_identity(std::uint32_t identity_slot) const {
        return identity_slot < identities_.size() ? identities_[identity_slot].body : nullptr;
    }
    Body *body_by_identity(std::uint32_t identity_slot, std::uint64_t generation) {
        if (generation == 0 || identity_slot >= identities_.size() || !identities_[identity_slot].body ||
            identities_[identity_slot].generation != generation)
            return nullptr;
        return identities_[identity_slot].body;
    }
    const Body *body_by_identity(std::uint32_t identity_slot, std::uint64_t generation) const {
        if (generation == 0 || identity_slot >= identities_.size() || !identities_[identity_slot].body ||
            identities_[identity_slot].generation != generation)
            return nullptr;
        return identities_[identity_slot].body;
    }
    Body *body_by_identity_gen32(std::uint32_t identity_slot, std::uint32_t generation32) {
        if (generation32 == 0 || identity_slot >= identities_.size() || !identities_[identity_slot].body)
            return nullptr;
        return static_cast<std::uint32_t>(identities_[identity_slot].generation) == generation32
                   ? identities_[identity_slot].body
                   : nullptr;
    }
    const Body *body_by_identity_gen32(std::uint32_t identity_slot, std::uint32_t generation32) const {
        if (generation32 == 0 || identity_slot >= identities_.size() || !identities_[identity_slot].body)
            return nullptr;
        return static_cast<std::uint32_t>(identities_[identity_slot].generation) == generation32
                   ? identities_[identity_slot].body
                   : nullptr;
    }
    std::size_t identity_capacity() const noexcept { return identities_.size(); }
    Body *body_at(std::size_t slot) {
        return slot < bodies_.size() ? bodies_[slot].get() : nullptr;
    }
    const Body *body_at(std::size_t slot) const {
        return slot < bodies_.size() ? bodies_[slot].get() : nullptr;
    }

    bool alive(BodyId handle) const {
        return world_identity_ && handle.world == *world_identity_ &&
               handle.index < identities_.size() && identities_[handle.index].body &&
               identities_[handle.index].generation == handle.generation;
    }

    // -----------------------------------------------------------------------
    // Body / Fixture Lifecycle
    // -----------------------------------------------------------------------
    Body &create_empty_body() {
        require_unlocked();
        auto body = allocate_body();
        body->use_default_shape = false;
        return add_body(std::move(body));
    }

    Fixture &add_fixture(Body &body, const Fixture &definition) {
        require_unlocked();
        if (body.use_default_shape)
            throw std::invalid_argument("Explicit fixtures require create_empty_body()");
        auto fixture = std::make_unique<Fixture>(definition);
        fixture->body = &body;
        auto &result = *fixture;
        body.fixtures.push_back(std::move(fixture));
        broadphase_dirty_ = true;
        all_sleeping_ = false;
        if (body.auto_mass)
            body.reset_mass_data();
        return result;
    }

    void destroy_fixture(Fixture &fixture) {
        require_unlocked();
        Body *const owner_body = fixture.body;
        wake_neighbors(*owner_body, false);
        const auto owner = reinterpret_cast<std::uintptr_t>(&fixture);
        drop_constraints_for([&](const Constraint &c) {
            return c.key[2] == owner || c.key[3] == owner;
        });
        contact_cache_.erase_if([&](const ContactKey &key, const CachedContact &) {
            return key[2] == owner || key[3] == owner;
        });
        forget_contacts(&fixture);
        std::erase_if(owner_body->fixtures, [&](const auto &p) { return p.get() == &fixture; });
        if (owner_body->auto_mass)
            owner_body->reset_mass_data();
        reindex_body(*owner_body);
        all_sleeping_ = false;
    }

    void destroy_joint(DistanceJoint &joint) {
        require_unlocked();
        if (joint.a) wake_neighbors(*joint.a);
        if (joint.b) wake_neighbors(*joint.b);
        std::erase_if(joints_, [&](const auto &p) { return p.get() == &joint; });
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        all_sleeping_ = false;
    }

    void destroy_body(Body &body) {
        require_unlocked();
        wake_neighbors(body);
        const auto it = std::find_if(bodies_.begin(), bodies_.end(),
                                     [&](const auto &p) { return p.get() == &body; });
        if (it == bodies_.end())
            return;
        const std::size_t index = static_cast<std::size_t>(it - bodies_.begin());
        const std::size_t last = bodies_.size() - 1;
        const Body *dead = &body;

        // Exit callbacks observe both live endpoints. Notify before changing
        // any identity or pair state so an exception leaves the world usable.
        if (on_trigger) {
            CallbackLock lock(locked_);
            for (auto key : active_triggers_) {
                const auto [sensor, other] = unpack_key(key);
                if (sensor == index || other == index)
                    on_trigger(*bodies_[sensor], *bodies_[other], false);
            }
        }
        identities_[body.identity_slot].body = nullptr;
        if (static_cast<std::uint32_t>(++identities_[body.identity_slot].generation) == 0u)
            ++identities_[body.identity_slot].generation;
        free_identities_.push_back(body.identity_slot);

        drop_constraints_for([&](const Constraint &c) { return c.a == dead || c.b == dead; });
        contact_cache_.erase_if([&](const ContactKey &key, const CachedContact &) {
            return key[0] == reinterpret_cast<std::uintptr_t>(dead) ||
                   key[1] == reinterpret_cast<std::uintptr_t>(dead);
        });
        std::erase_if(joints_, [&](const auto &p) { return p->a == dead || p->b == dead; });
        joint_filter_dirty_ = true;
        for (auto &f : body.fixtures)
            forget_contacts(f.get());

        // Remap active trigger slot keys.
        std::vector<std::uint64_t> remapped;
        remapped.reserve(active_triggers_.size());
        for (auto key : active_triggers_) {
            const auto [i, j] = unpack_key(key);
            if (i == index || j == index)
                continue;
            const std::size_t a = (i == last) ? index : i;
            const std::size_t b = (j == last) ? index : j;
            remapped.push_back(trigger_key(a, b));
        }
        std::sort(remapped.begin(), remapped.end());
        remapped.erase(std::unique(remapped.begin(), remapped.end()), remapped.end());
        active_triggers_ = std::move(remapped);

        // Local broadphase proxy swap-and-pop.
        drop_body_proxies(index);
        if (index < neighbors_.size()) {
            for (std::size_t other : neighbors_[index]) {
                if (other < neighbors_.size())
                    erase_sorted(neighbors_[other], index);
            }
            broadphase_candidate_count_ -= neighbors_[index].size();
        }
        if (index != last && last < body_first_proxy_.size()) {
            for (std::uint32_t p = body_first_proxy_[last]; p != kNoFixture; p = proxies_[p].next)
                proxies_[p].body = static_cast<std::uint32_t>(index);
            if (last < neighbors_.size()) {
                for (std::size_t other : neighbors_[last]) {
                    if (other < neighbors_.size() && other != index) {
                        erase_sorted(neighbors_[other], last);
                        insert_sorted(neighbors_[other], index);
                    }
                }
            }
        }

        bodies_[index]->mutation_log_ = nullptr;
        bodies_[index] = std::move(bodies_[last]);
        bodies_.pop_back();
        if (index != last)
            bodies_[index]->slot = static_cast<std::uint32_t>(index);

        move_slot(body_first_proxy_, index, last);
        move_slot(body_bounds_, index, last);
        move_slot(body_radius_, index, last);
        move_slot(sync_transform_, index, last);
        move_slot(sync_type_, index, last);
        nonstatic_slots_valid_ = false;
        move_slot(sync_default_, index, last);
        move_slot(sync_fixture_count_, index, last);
        move_slot(sync_geom_hash_, index, last);
        move_slot(neighbors_, index, last);
        move_slot(edit_transform_, index, last);
        move_slot(edit_type_, index, last);
        move_slot(edit_geom_ver_, index, last);
        move_slot(edit_mat_ver_, index, last);
        move_slot(edit_filter_ver_, index, last);
        move_slot(edit_geom_hash_, index, last);
        move_slot(edit_prop_hash_, index, last);
        move_slot(edit_default_, index, last);
        move_slot(edit_fixture_count_, index, last);
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
        move_adaptive_slot(index, last);

        // Remap surviving constraints referencing `last`.
        if (index != last) {
            for (auto &c : constraints_) {
                if (c.body_a == last) c.body_a = static_cast<std::uint32_t>(index);
                if (c.body_b == last) c.body_b = static_cast<std::uint32_t>(index);
            }
        }
        if (external_mutations_)
            external_mutations_->clear();
        all_sleeping_ = false;
        solver_islands_valid_ = false;
        contacts_stale_ = true;
    }

    // -----------------------------------------------------------------------
    // Joint Factories (2D-parity 6 joints + BallSocketJoint)
    // -----------------------------------------------------------------------
    DistanceJoint &add_distance_joint(Body &a, Body &b, float length,
                                      Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<DistanceJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->length = length;
        DistanceJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    SpringJoint &add_spring_joint(Body &a, Body &b, float length, float stiffness = 0.5f,
                                  Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<SpringJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->length = length;
        joint->spring_stiffness = stiffness;
        SpringJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    BallSocketJoint &add_ball_socket_joint(Body &a, Body &b, Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<BallSocketJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->reference_rotation = (a.transform.rotation.conjugate() * b.transform.rotation).normalized();
        joint->collide_connected = false;
        BallSocketJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    BallSocketJoint &add_ball_socket_joint_at(Body &a, Body &b, Vec3 world_point) {
        return add_ball_socket_joint(a, b, inv_transform_point(a.transform, world_point),
                                     inv_transform_point(b.transform, world_point));
    }

    HingeJoint &add_hinge_joint(Body &a, Body &b, Vec3 local_axis_a = {0, 0, 1},
                                Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<HingeJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        const Vec3 ax = local_axis_a.length_squared() > 1.0e-12f ? local_axis_a.normalized() : Vec3{0, 0, 1};
        joint->local_axis_a = ax;
        const Vec3 world_ax = quat_rotate(a.transform.rotation, ax).normalized();
        joint->local_axis_b = quat_inv_rotate(b.transform.rotation, world_ax).normalized();
        joint->reference_rotation = (a.transform.rotation.conjugate() * b.transform.rotation).normalized();
        joint->collide_connected = false;
        HingeJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    HingeJoint &add_hinge_joint_at(Body &a, Body &b, Vec3 world_point, Vec3 world_axis = {0, 0, 1}) {
        const Vec3 la = quat_inv_rotate(a.transform.rotation, world_axis).normalized();
        return add_hinge_joint(a, b, la, inv_transform_point(a.transform, world_point),
                               inv_transform_point(b.transform, world_point));
    }

    PrismaticJoint &add_prismatic_joint(Body &a, Body &b, Vec3 local_axis_a = {1, 0, 0},
                                        Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<PrismaticJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->local_axis_a = local_axis_a.length_squared() > 1.0e-12f ? local_axis_a.normalized() : Vec3{1, 0, 0};
        joint->reference_rotation = (a.transform.rotation.conjugate() * b.transform.rotation).normalized();
        joint->collide_connected = false;
        PrismaticJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    PrismaticJoint &add_prismatic_joint_at(Body &a, Body &b, Vec3 world_point, Vec3 world_axis) {
        const Vec3 la = quat_inv_rotate(a.transform.rotation, world_axis).normalized();
        return add_prismatic_joint(a, b, la, inv_transform_point(a.transform, world_point),
                                   inv_transform_point(b.transform, world_point));
    }

    WeldJoint &add_weld_joint(Body &a, Body &b, Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<WeldJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->reference_rotation = (a.transform.rotation.conjugate() * b.transform.rotation).normalized();
        joint->collide_connected = false;
        WeldJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    WeldJoint &add_weld_joint_at(Body &a, Body &b, Vec3 world_point) {
        return add_weld_joint(a, b, inv_transform_point(a.transform, world_point),
                              inv_transform_point(b.transform, world_point));
    }

    WheelJoint &add_wheel_joint(Body &a, Body &b, Vec3 local_axis_a = {0, 1, 0},
                                Vec3 anchor_a = {}, Vec3 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<WheelJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->local_axis_a = local_axis_a.length_squared() > 1.0e-12f ? local_axis_a.normalized() : Vec3{0, 1, 0};
        joint->collide_connected = false;
        WheelJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        solver_islands_valid_ = false;
        wake_neighbors(a);
        wake_neighbors(b);
        return ref;
    }

    WheelJoint &add_wheel_joint_at(Body &a, Body &b, Vec3 world_point, Vec3 world_axis) {
        const Vec3 la = quat_inv_rotate(a.transform.rotation, world_axis).normalized();
        return add_wheel_joint(a, b, la, inv_transform_point(a.transform, world_point),
                               inv_transform_point(b.transform, world_point));
    }

    // -----------------------------------------------------------------------
    // Step
    // -----------------------------------------------------------------------
    void step(float dt = -1.0f) {
        if (dt < 0.0f)
            dt = config_.fixed_timestep;
        if (!std::isfinite(dt) || dt <= 0.0f)
            return;
        require_unlocked();
        CallbackLock lock(locked_);

        step_statistics_ = StepStatistics{};
        ccd_statistics_ = CcdStatistics{};
        ccd_statistics_.advanced_time = dt;
        contact_build_ran_ = false;
        any_dynamic_awake_this_step_ = false;
        ++motion_epoch_;
        ++hash_epoch_;

        if (config_.adaptive.enabled || config_.render_interpolation)
            capture_prev_transforms();

        for (const auto &joint : joints_) joint->clear_inactive_impulses();
        refresh_joint_filter();
        const auto cache_start = config_.detailed_profiling ? detail_clock() : std::chrono::steady_clock::time_point{};
        invalidate_edited_contacts();
        if (config_.detailed_profiling)
            step_statistics_.cache_ms += milliseconds(cache_start);

        const int substeps = config_.adaptive.enabled
                                 ? std::clamp(config_.adaptive.fast_substeps, 1, kMaxSubsteps)
                                 : std::clamp(config_.substeps, 1, kMaxSubsteps);
        const float window = dt / static_cast<float>(substeps);

        // Stationary world zero-overhead fast path (exact parity with physics2d).
        if (all_sleeping_ && joints_.empty() && !joint_filter_changed_ && !contact_filter &&
            !broadphase_dirty_ && !contacts_stale_ && dirty_bodies_.empty() &&
            built_body_count_ == bodies_.size() && built_joint_count_ == 0 &&
            sleep_body_count_ == bodies_.size() && sleep_constraint_count_ == constraints_.size() &&
            sleep_joint_count_ == 0 && window == built_dt_ && !built_with_filter_) {
            bool still_stationary = true;
            auto check_stationary = [&](const Body &b) {
                if (b.type == BodyType::Dynamic) {
                    if (!b.sleeping || b.force.length_squared() != 0.0f || b.torque.length_squared() != 0.0f ||
                        b.velocity.length_squared() != 0.0f || b.angular_velocity.length_squared() != 0.0f) {
                        still_stationary = false;
                    }
                } else if (b.type == BodyType::Kinematic) {
                    if (b.velocity.length_squared() != 0.0f || b.angular_velocity.length_squared() != 0.0f) {
                        still_stationary = false;
                    }
                }
            };
            if (nonstatic_slots_valid_) {
                for (std::size_t idx : nonstatic_slots_) {
                    check_stationary(*bodies_[idx]);
                    if (!still_stationary) break;
                }
            } else {
                for (const auto &p : bodies_) {
                    check_stationary(*p);
                    if (!still_stationary) break;
                }
            }
            if (still_stationary) {
                step_statistics_.unchanged_contact_steps = static_cast<std::size_t>(substeps);
                step_statistics_.stationary_steps = static_cast<std::size_t>(substeps);
                step_statistics_.constraints = constraints_.size();
                step_statistics_.active_constraints = 0;
                step_statistics_.solver_islands = 0;
                step_statistics_.sleep_groups = cached_sleep_groups_;
                if (external_mutations_)
                    external_mutations_->clear();
                simulation_time_ += dt;
                return;
            }
        }

        if (config_.adaptive.enabled) {
            advance_adaptive(dt);
        } else if ((config_.lightweight_substeps || config_.single_detect) && substeps > 1) {
            advance_lightweight(dt, substeps);
        } else {
            for (int s = 0; s < substeps; ++s)
                advance(window, s == 0, s + 1 == substeps);
        }

        clear_forces();

        if (on_post_solve)
            dispatch_post_solve();

        evaluate_breakable_joints(window);

        const auto sleep_start = detail_clock();
        update_sleep();
        step_statistics_.sleeping_ms += milliseconds(sleep_start);

        if (config_.track_direct_field_writes)
            capture_edit_state();
        // A callback can edit static geometry after the last broadphase sync.
        if (!config_.enable_broadphase || on_post_solve || on_pre_solve || on_contact || on_trigger || contact_filter)
            nonstatic_slots_valid_ = false;
        if (external_mutations_)
            external_mutations_->clear();
        if (contact_build_ran_)
            save_constraints(window);

        simulation_time_ += dt;
    }

    // -----------------------------------------------------------------------
    // Queries & QueryBatch (exact parity with physics2d::World)
    // -----------------------------------------------------------------------
    using QueryFilter = std::function<bool(const Body &, const Fixture *)>;

    class QueryBatch {
      public:
        QueryBatch(const QueryBatch &) = delete;
        QueryBatch &operator=(const QueryBatch &) = delete;

        std::vector<Body *> query_aabb(const AABB &area, const QueryFilter &filter = {}) const {
            return world_.query_aabb_impl(area, false, filter);
        }
        std::optional<RaycastHit> raycast(Vec3 origin, Vec3 direction,
                                          float distance = std::numeric_limits<float>::max(),
                                          const QueryFilter &filter = {}) const {
            return world_.raycast_impl(origin, direction, distance, false, filter);
        }
        std::optional<ShapeCastHit> shape_cast(const Shape &shape, Transform start, Vec3 translation,
                                               float max_fraction = 1.0f, const Body *ignore = nullptr,
                                               const QueryFilter &filter = {}) const {
            return world_.shape_cast_impl(shape, start, translation, max_fraction, ignore, false, filter);
        }
        std::optional<ClosestPointHit> closest_point(Vec3 point,
                                                     float max_distance = std::numeric_limits<float>::max(),
                                                     const Body *ignore = nullptr,
                                                     const QueryFilter &filter = {}) const {
            return world_.closest_point_impl(point, max_distance, ignore, false, filter);
        }
        std::vector<Body *> overlap_shape(const Shape &shape, Transform transform,
                                          const QueryFilter &filter = {}) const {
            return world_.overlap_shape_impl(shape, transform, false, filter);
        }

      private:
        friend class World;
        explicit QueryBatch(const World &world) : world_(world) {}
        const World &world_;
    };

    template <class Callback>
    void query_batch(Callback &&callback) {
        require_unlocked();
        CallbackLock lock(locked_);
        if (config_.enable_broadphase)
            sync_broadphase(true);
        const QueryBatch batch(*this);
        callback(batch);
    }

    std::vector<Body *> query_aabb(const AABB &area, const QueryFilter &filter = {}) const {
        return query_aabb_impl(area, true, filter);
    }
    std::optional<RaycastHit> raycast(Vec3 origin, Vec3 direction,
                                      float distance = std::numeric_limits<float>::max(),
                                      const QueryFilter &filter = {}) const {
        return raycast_impl(origin, direction, distance, true, filter);
    }
    std::optional<ShapeCastHit> shape_cast(const Shape &shape, Transform start, Vec3 translation,
                                           float max_fraction = 1.0f, const Body *ignore = nullptr,
                                           const QueryFilter &filter = {}) const {
        return shape_cast_impl(shape, start, translation, max_fraction, ignore, true, filter);
    }
    std::optional<ClosestPointHit> closest_point(Vec3 point,
                                                 float max_distance = std::numeric_limits<float>::max(),
                                                 const Body *ignore = nullptr,
                                                 const QueryFilter &filter = {}) const {
        return closest_point_impl(point, max_distance, ignore, true, filter);
    }
    std::vector<Body *> overlap_shape(const Shape &shape, Transform transform,
                                      const QueryFilter &filter = {}) const {
        return overlap_shape_impl(shape, transform, true, filter);
    }

    struct BodySets {
        std::vector<std::uint32_t> active;
        std::vector<std::uint32_t> sleeping;
        std::vector<std::uint32_t> kinematic;
        std::vector<std::uint32_t> static_bodies;
        std::vector<std::uint32_t> dirty;
    };
    BodySets body_sets() const {
        BodySets sets;
        for (std::size_t i = 0; i < bodies_.size(); ++i) {
            const Body &b = *bodies_[i];
            const auto slot = static_cast<std::uint32_t>(i);
            if (b.type == BodyType::Static) sets.static_bodies.push_back(slot);
            else if (b.type == BodyType::Kinematic) sets.kinematic.push_back(slot);
            else if (b.sleeping) sets.sleeping.push_back(slot);
            else sets.active.push_back(slot);
        }
        for (std::size_t s : dirty_bodies_)
            sets.dirty.push_back(static_cast<std::uint32_t>(s));
        return sets;
    }

    // Read-only rendering interpolation between previous and current step poses (position Lerp + Quat Slerp).
    Transform sample_transform(const Body &body, float alpha) const {
        const float t = std::clamp(alpha, 0.0f, 1.0f);
        if (body.slot >= prev_transforms_.size())
            return body.transform;
        const Transform &a = prev_transforms_[body.slot];
        const Transform &b = body.transform;
        return {a.position + (b.position - a.position) * t,
                Quat::slerp(a.rotation, b.rotation, t).normalized()};
    }

  private:
    friend class BodyBuilder;

    static std::uint64_t next_world_identity() {
        static std::atomic<std::uint64_t> counter{1};
        return counter.fetch_add(1, std::memory_order_relaxed);
    }

    struct BodyDeleter {
        core::ObjectPool<Body> *pool{};
        void operator()(Body *p) const noexcept {
            if (!p) return;
            if (pool) pool->destroy(p);
            else delete p;
        }
    };
    using BodyPtr = std::unique_ptr<Body, BodyDeleter>;

    BodyPtr allocate_body() {
        if (!body_pool_)
            body_pool_ = std::make_unique<core::ObjectPool<Body>>(256);
        return BodyPtr(body_pool_->create(), BodyDeleter{body_pool_.get()});
    }

    Body &add_body(BodyPtr body) {
        require_unlocked();
        const std::uint32_t slot = static_cast<std::uint32_t>(bodies_.size());
        body->slot = slot;
        body->mutation_log_ = external_mutations_.get();
        if (!free_identities_.empty()) {
            const std::uint32_t id_slot = free_identities_.back();
            free_identities_.pop_back();
            identities_[id_slot].body = body.get();
            body->identity_slot = id_slot;
        } else {
            const std::uint32_t id_slot = static_cast<std::uint32_t>(identities_.size());
            identities_.push_back(Identity{body.get(), 1});
            body->identity_slot = id_slot;
        }
        Body &ref = *body;
        bodies_.push_back(std::move(body));
        nonstatic_slots_valid_ = false;
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
        broadphase_dirty_ = true;
        all_sleeping_ = false;
        solver_islands_valid_ = false;
        contacts_stale_ = true;
        return ref;
    }

#define BUTTER_PHYSICS3D_WORLD_IMPL
#include "butter/physics3d/detail/world_broadphase.h"
#include "butter/physics3d/detail/world_contacts.h"
#include "butter/physics3d/detail/support_load.h"
#include "butter/physics3d/detail/world_solver.h"
#include "butter/physics3d/detail/world_step.h"
#include "butter/physics3d/detail/world_adaptive.h"
#undef BUTTER_PHYSICS3D_WORLD_IMPL

    Config config_{};
    core::CollisionMatrix collision_matrix_{};
    void evaluate_breakable_joints(float dt) {
        if (joints_.empty() || dt <= 0.0f)
            return;
        bool any_broken = false;
        for (auto &jp : joints_) {
            if (!jp || !jp->enabled || jp->broken) continue;
            if (jp->break_force <= 0.0f && jp->break_torque <= 0.0f) continue;
            const float rf = jp->reaction_force(dt);
            const float rt = jp->reaction_torque(dt);
            const float excess_f = (jp->break_force > 0.0f && rf > jp->break_force) ? (rf - jp->break_force) : 0.0f;
            const float excess_t = (jp->break_torque > 0.0f && rt > jp->break_torque) ? (rt - jp->break_torque) : 0.0f;
            if (excess_f > 0.0f || excess_t > 0.0f) {
                if (jp->max_damage > 0.0f) {
                    jp->damage += (excess_f + excess_t) * dt;
                    if (jp->damage < jp->max_damage) continue;
                }
                jp->broken = true;
                jp->enabled = false;
                any_broken = true;
                if (on_joint_break)
                    on_joint_break(JointBreakEvent{jp.get(), jp->a, jp->b, rf, rt});
            }
        }
        if (any_broken) {
            for (auto &jp : joints_) {
                if (jp && jp->broken) {
                    if (jp->a) wake_neighbors(*jp->a);
                    if (jp->b) wake_neighbors(*jp->b);
                }
            }
            std::erase_if(joints_, [](const auto &p) { return !p || p->broken; });
            joint_filter_dirty_ = true;
            solver_islands_valid_ = false;
            all_sleeping_ = false;
        }
    }
    std::shared_ptr<std::uint64_t> world_identity_;
    std::unique_ptr<MutationLog> external_mutations_;
    std::unique_ptr<core::ObjectPool<Body>> body_pool_;
    std::vector<BodyPtr> bodies_;
    std::vector<std::unique_ptr<DistanceJoint>> joints_;
    std::vector<Identity> identities_;
    std::vector<std::uint32_t> free_identities_;

    DynamicTree tree_;
    std::vector<Proxy> proxies_;
    std::uint32_t free_proxy_{kNoFixture};
    std::vector<std::uint32_t> body_first_proxy_;
    std::vector<AABB> body_bounds_;
    std::vector<float> body_radius_;
    std::vector<std::vector<std::size_t>> neighbors_;
    std::vector<Transform> sync_transform_;
    std::vector<BodyType> sync_type_;
    std::vector<bool> sync_default_;
    std::vector<std::size_t> sync_fixture_count_;
    std::vector<std::uint64_t> sync_geom_hash_;
    std::vector<std::size_t> moved_bodies_;
    std::vector<std::size_t> nonstatic_slots_;
    bool nonstatic_slots_valid_{false};
    std::size_t static_trigger_count_{0};
    bool edit_registry_covers_sync_{false};
    bool edit_states_full_dirty_{true};
    mutable std::vector<std::uint32_t> sync_inspect_stamp_;
    mutable std::uint32_t sync_inspect_epoch_{0};
    std::vector<std::pair<std::size_t, std::size_t>> sparse_pairs_;
    bool broadphase_dirty_{true};
    float broadphase_synced_margin_{-1.0f};
    std::size_t broadphase_candidate_count_{0};

    std::vector<Transform> edit_transform_;
    std::vector<BodyType> edit_type_;
    std::vector<std::uint32_t> edit_geom_ver_;
    std::vector<std::uint32_t> edit_mat_ver_;
    std::vector<std::uint32_t> edit_filter_ver_;
    std::vector<std::uint64_t> edit_geom_hash_;
    std::vector<std::uint64_t> edit_prop_hash_;
    std::vector<bool> edit_default_;
    std::vector<std::size_t> edit_fixture_count_;
    std::vector<std::size_t> dirty_bodies_;

    std::vector<Constraint> constraints_;
    std::vector<std::size_t> active_constraints_;
    ContactPoints points_;
    ContactCache contact_cache_;
    std::vector<ContactKey> active_contacts_;
    std::vector<std::uint64_t> active_triggers_;

    std::vector<std::pair<std::uintptr_t, std::uintptr_t>> joint_no_collide_pairs_;
    bool joint_filter_dirty_{false};
    bool joint_filter_changed_{false};

    std::vector<SolverBody> solver_bodies_;
    std::vector<SolverIsland> solver_island_storage_;
    std::span<SolverIsland> solver_islands_;
    bool solver_islands_valid_{false};

    std::vector<Transform> prev_transforms_;
    std::vector<AdaptiveIslandState> adaptive_states_;
    int adaptive_skip_counter_{0};

    mutable StepStatistics step_statistics_{};
    CcdStatistics ccd_statistics_{};
    double simulation_time_{0.0};
    std::uint64_t motion_epoch_{0};
    std::uint32_t hash_epoch_{0};
    std::size_t built_body_count_{0};
    std::size_t built_joint_count_{0};
    float built_dt_{0.0f};
    bool built_with_filter_{false};
    std::size_t sleep_body_count_{0};
    std::size_t sleep_constraint_count_{0};
    std::size_t sleep_joint_count_{0};
    std::size_t cached_sleep_groups_{0};
    bool all_sleeping_{false};
    bool contacts_stale_{true};
    bool contact_build_ran_{false};
    bool any_dynamic_awake_this_step_{false};
    bool locked_{false};
};

inline Body &BodyBuilder::build() {
    auto body = world_.allocate_body();
    body->type = type_;
    body->transform = {position_, rotation_};
    body->linear_lock_mask = linear_lock_mask_;
    body->velocity = body->project_linear(velocity_);
    body->angular_velocity = angular_velocity_;
    body->mass = (type_ != BodyType::Dynamic) ? 0.0f : mass_;
    body->inverse_mass = body->mass > 0.0f ? 1.0f / body->mass : 0.0f;
    body->shape = std::move(shape_);
    body->material = material_;
    body->trigger = trigger_;
    body->bullet = bullet_;
    body->fixed_rotation = fixed_rotation_;
    body->gravity_enabled = gravity_enabled_;
    body->linear_damping = linear_damping_;
    body->angular_damping = angular_damping_;
    body->collision_group = group_;
    body->collision_mask = mask_;

    if (body->type != BodyType::Dynamic) {
        body->inertia = body->inverse_inertia = Mat3::zero();
        body->local_center = {};
        body->auto_mass = false;
        return world_.add_body(std::move(body));
    }

    MassData data = mass_data(body->shape, density_ > 0.0f ? density_ : 1.0f);
    if (density_ > 0.0f && data.mass > 0.0f) {
        body->mass = data.mass;
        body->inverse_mass = 1.0f / body->mass;
    } else if (data.mass > 0.0f) {
        data.inertia = mat3_scale(data.inertia, body->mass / data.mass);
    } else {
        data.inertia = Mat3::scale(body->mass * 0.4f);
    }
    body->inertia = data.inertia;
    body->inverse_inertia = body->fixed_rotation ? Mat3::zero() : mat3_inverse(body->inertia);
    body->local_center = data.center;
    body->auto_mass = false;
    return world_.add_body(std::move(body));
}

} // namespace butter::physics3d
