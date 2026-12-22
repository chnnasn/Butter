#pragma once

#include "butter/core/collision_matrix.h"
#include "butter/core/object_pool.h"
#include "butter/material.h"
#include "butter/physics2d/broadphase.h"
#include "butter/physics2d/ccd.h"
#include "butter/physics2d/detail/body.h"
#include "butter/physics2d/detail/builder.h"
#include "butter/physics2d/detail/contact_cache.h"
#include "butter/physics2d/detail/joints.h"
#include "butter/physics2d/query.h"
#include "butter/physics2d/shapes.h"
#include "butter/physics2d/softness.h"
#include "butter/physics2d/solver_packet.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace butter::physics2d {

class World {
  public:
    // Upper bound `Config::substeps` is clamped to. Past a few windows the
    // per-window detection cost outgrows anything the extra position passes
    // buy, and an unbounded value is a foot-gun rather than a knob.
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
        std::size_t isolated_kinematics{};
        float max_speed{}, max_angular_speed{}, max_penetration{}, max_correction{};
        // Contact-management breakdown. A step walks the candidate pairs up to
        // three times (velocity build, post-integration build, event
        // transitions). These counters say where `detection_ms` goes and how
        // much of the work the reuse paths avoided, so a change to contact
        // management can be judged without guessing.
        //
        //   pairs_ms      candidate enumeration, fixture pairing, filtering and
        //                 the persistent-cache lookup (broadphase_ms is the
        //                 proxy re-filing and partner-list refresh inside it)
        //   narrow_ms     geometry detection (test / separation / manifold)
        //   assemble_ms   constraint assembly and warm-start matching
        //   events_ms     contact/trigger transition bookkeeping
        //   save_ms       flushing the built contacts into the persistent cache
        double pairs_ms{}, narrow_ms{}, assemble_ms{}, events_ms{}, save_ms{};
        double broadphase_ms{};
        std::size_t candidate_pairs{}, fixture_pairs{}, narrow_tests{}, reused_manifolds{};
        // Steps on which the contact set was provably unchanged, so the whole
        // build (and its cache round trip) was skipped.
        std::size_t unchanged_contact_steps{};
        // Steps on which only the contacts of the bodies that moved were
        // re-detected, and every surviving constraint was rewritten in place
        // instead of the whole set being rebuilt.
        std::size_t refreshed_contact_steps{};
        std::size_t query_sync_scans{}, joint_filter_checks{};
        std::size_t solver_island_builds{}, solver_island_reuses{};
        std::size_t simd_packets{};
        std::size_t color_waves{};
        std::size_t translated_manifolds{};
        std::size_t velocity_constraint_visits_saved{}; // Visits avoided by convergence or a direct solve.
        std::size_t direct_stack_solves{}, direct_chain_solves{};
        // Per velocity pass, before iteration. Four scheduled contacts per packet.
        std::size_t color_builds{}, color_edges_reused{}, colored_contact_visits{}, mixed_packets{};
        std::size_t toi_refresh_windows{}, detection_passes{};
        double color_build_ms{}, packet_prepare_ms{}; // detailed_profiling only
        // P0/Adaptive observability counters (never read by solver decisions).
        std::size_t contact_visits{}, iteration_count{};
        std::size_t fast_islands{}, slow_islands{}, promoted_islands{}, demoted_islands{};
        std::size_t analytic_islands{}, analytic_fallbacks{};
        std::size_t gated_narrow_skips{}, gated_ccd_skips{};
        float max_island_residual{}, max_island_activity{};
        double activity_ms{}, bucket_switch_ms{};
    };
    struct ContactDiagnostic {
        Body *a{}, *b{};
        Vec2 velocity_a{}, velocity_b{}, normal{};
        float penetration{};
        Transform before_a{}, before_b{}, after_a{}, after_b{};
        bool after_integration{}; // false denotes a position-solver correction.
    };
    // Pre-solve callback payload: invoked after manifold assembly and before
    // warm-start/velocity solve. Set `enabled = false` to disable the contact
    // for this step (e.g. one-way platforms), or override friction/restitution.
    struct PreSolveContact {
        Body *body_a{};
        Body *body_b{};
        Fixture *fixture_a{};
        Fixture *fixture_b{};
        Vec2 normal{};
        Vec2 point{};
        float separation{0};
        float friction{0};
        float restitution{0};
        bool enabled{true};
    };
    // Post-solve callback payload: invoked once per step after velocity solving
    // with the solved normal and tangential impulse sums for each active contact.
    struct PostSolveContact {
        Body *body_a{};
        Body *body_b{};
        Fixture *fixture_a{};
        Fixture *fixture_b{};
        Vec2 normal{};
        float normal_impulse{0};
        float tangent_impulse{0};
    };
    struct JointBreakEvent {
        DistanceJoint *joint{};
        Body *body_a{};
        Body *body_b{};
        float force{0.0f};
        float torque{0.0f};
    };
    // Optional first-error trace at post-integration detection and position updates.
    std::function<void(const ContactDiagnostic &)> on_contact_diagnostic;
    std::function<void(PreSolveContact &)> on_pre_solve;
    std::function<void(const PostSolveContact &)> on_post_solve;
    std::function<void(const JointBreakEvent &)> on_joint_break;

    core::CollisionMatrix &collision_matrix() noexcept { return collision_matrix_; }
    const core::CollisionMatrix &collision_matrix() const noexcept { return collision_matrix_; }
    void enable_collision_matrix_filter() {
        contact_filter = collision_matrix_.as_contact_filter<Fixture>();
    }
    const StepStatistics &step_statistics() const { return step_statistics_; }
    // Read-only sum of active normal impulses currently stored in contact points
    // (always in `fast_window` units after step() when adaptive is enabled).
    double total_active_normal_impulse() const {
        double sum = 0.0;
        for (auto ci : active_constraints_) {
            const auto &c = constraints_[ci];
            for (int k = 0; k < c.count; ++k)
                sum += double(points_.hot[std::size_t(c.point_begin + k)].normal_impulse);
        }
        return sum;
    }
    double simulation_time() const { return simulation_time_; }

    struct Config {
        Vec2 gravity{0, -9.81f};
        int solver_iterations{8};
        float fixed_timestep{1.0f / 60.0f};
        SolverMode solver_mode{SolverMode::Impulse};
        bool enable_broadphase{true};
        // Extra width of the dynamic-tree fat AABBs. Negative selects the
        // automatic margin derived from the CCD tolerance.
        float broadphase_fat_margin{-1};
        float max_position_correction{0.2f};
        CcdSettings ccd{};
        // Integration/solve windows per step. 1 is the classic single-window
        // step and reproduces every existing trajectory bit for bit. Raising it
        // trades solver iterations for sub-stepping, which is the lever that
        // actually buys stacking accuracy per unit of time: see
        // benchmarks/bench_2d_solver_quality.cpp for the measurements.
        //
        // Declared last on purpose. `Config` is an aggregate that callers
        // initialise positionally, so inserting a field anywhere but the end
        // would silently reinterpret their arguments.
        int substeps{1};
        // Re-detect only the contacts of the bodies that moved, rewriting the
        // constraints in place, instead of rebuilding the whole contact set
        // whenever anything did. It is a pure implementation choice and never
        // changes the result -- a scene where most bodies move falls back to
        // the rebuild on its own -- so it exists here to let a test run both
        // ways and compare.
        bool incremental_contacts{true};
        // Legacy impulse under-relaxation (N/m): adds 1/(dt^2*k) to
        // effective-mass denominators. This is not a spring model. Use
        // contact_hertz/contact_damping_ratio for experimental soft contacts.
        // Historical comparisons before the substep-force fix are superseded.
        float contact_stiffness{0};
        // Solve each island's joints inside the contact iteration instead of
        // sweeping every joint after every contact. A joint and a contact that
        // share a body then see each other's corrections within the same
        // iteration rather than one sweep later.
        //
        // Measured on a 24-link chain whose links also touch (the scene in
        // tests/test_2d_solver_options.cpp, default budget): the worst joint gap
        // during the swing is 0.00447 m interleaved against 0.00865 m separate,
        // so it halves the transient. The *settled* gap is the same reading
        // either way -- both are at the float resolution of a six-metre world --
        // because the equilibrium the two arrangements converge to is the same
        // and only the path to it differs. A chain is therefore the reason to
        // turn this on, and it is not a stacking lever:
        // benchmarks/bench_2d_solver_quality.cpp shows the tall stack and mass
        // ratio scenes (which have no joints) are unaffected, and the steady
        // reading on its own joint chain is at numerical noise either way.
        //
        // The cost is proportional to the island's joint count, not to the
        // scene: joints are solved `solver_iterations` times instead of once.
        // Off by default because it is a different solve order, and the default
        // order is what every existing trajectory was recorded against.
        bool interleave_joints{false};
        // Fraction of local overlap corrected per positional sweep. The
        // isolated correction scales linearly; a coupled stack's final error
        // need not be monotone because rotations/contact topology can change.
        float position_relaxation{0.2f};
        // Fine-grained clocks inside contact loops are opt-in. Coarse phase
        // timings and operation counts remain available in either mode.
        bool detailed_profiling{false};
        bool cache_solver_islands{true};
        bool buffered_velocities{true};
        // Optional host task scheduler. It must invoke each index exactly once
        // and join all tasks before returning. Only disjoint contact islands
        // run here; collision queries, callbacks and joints remain serial.
        std::function<void(std::size_t, const std::function<void(std::size_t)> &)> parallel_for;
        // Experimental full spring/damper contact solve with a post-integration
        // unbiased relaxation pass. Zero retains the established rigid solver.
        float contact_hertz{0};
        float contact_damping_ratio{1};
        // Pack independent single-contact islands of the same point count. Other islands
        // retain the scalar/block solver; packet execution is opt-in.
        bool simd_contacts{false};
        // Conservative local-anchor reuse for axis-aligned box faces moving
        // only along their contact normal. All other motion uses narrow phase.
        bool translated_box_contacts{false};
        // Automatic contact-only budget: up to four sweeps (three in lightweight
        // windows). Jointed islands in standard windows keep their solver budget. Positive values
        // set an explicit budget; zero retains the legacy per-window behavior.
        int position_iterations{-1};
        // When true (default), every step scans public body/fixture fields to
        // catch direct writes that bypassed controlled setters. Engines that
        // exclusively mutate through setters can set this to false to eliminate
        // the per-step snapshot comparison and capture passes.
        bool track_direct_field_writes{true};
        // When true with `substeps > 1`, broadphase and contact detection run
        // once per frame while the substeps perform lightweight velocity solve,
        // integration and position/relaxation passes (Box2D-v3 style).
        bool lightweight_substeps{false};
        // Graph-colored contact packets. Single-step rigid waves preserve the
        // sequential order on every writable body. Substeps and soft contacts
        // allow greedy coloring across the island.
        bool graph_colored_simd{false};
        // Unbiased velocity relaxation iterations per substep when using
        // lightweight soft contacts (TGS). 0 defaults to 1 (Box2D-v3 style).
        int relaxation_iterations{0};
        // Positive tolerance in m/s allows converged rigid contact sweeps to stop early.
        float velocity_tolerance{0};
        // Reorder each island's velocity contacts by load and impact severity.
        bool prioritize_contacts{false};
        // Use truncated bfloat16 friction coefficients in intermediate SIMD sweeps.
        // Impulses, body state and the first and final sweeps stay in float.
        bool compact_packet_friction{false};
        // Detect once per frame, refreshing before projection on a new TOI pair
        // or CCD limit. Disable for full pre/post detection in standard windows.
        bool single_detect{true};
        // Island-level dual-bucket adaptive substeps, cold-start support load
        // warm-start seeding, and conservative motion-gated detection.
        // Disabled by default: when `enabled == false`, the engine executes
        // the exact pre-existing solver path bit-for-bit.
        // Note: when `enabled == true`, `fast_substeps` overrides `Config::substeps`.
        struct AdaptiveSolverConfig {
            bool enabled{false};
            int fast_substeps{4}; // Overrides Config::substeps when enabled == true.
            int slow_substeps{1};
            float promote_score{0.25f};
            float demote_score{0.05f};
            int demote_quiet_frames{12};
            int min_island_contacts{1};
            float impulse_residual_tolerance{0.02f};
            bool analytic_load_warmstart{false};
            int analytic_min_island_size{4};
            int analytic_max_island_size{64};
            float analytic_fallback_residual{0.35f};
            bool motion_gated_detection{false};
            int motion_gate_max_skip_frames{2}; // Hard upper bound on consecutive gated skips.
        };
        AdaptiveSolverConfig adaptive{};
        // Opt-in previous-step transform capture for `sample_transform(body, alpha)`.
        // Automatically active when `adaptive.enabled == true`; off by default so
        // callers who do not use rendering interpolation pay zero per-step copy cost.
        bool render_interpolation{false};

        // Direct normal and moment balance for rigid, axis-aligned support chains.
        bool direct_stack_solver{true};
        // Block elimination for ordered, contact-free open hinge chains in a single window.
        bool direct_chain_solver{true};

        // Recommended configuration presets (hides 20+ low-level research knobs).
        // 1. Balanced real-time 2D game preset (Box2D 2.4.1 semantics & speed).
        static Config game_default() {
            Config c;
            c.ccd.bullets_only = true;
            c.position_iterations = 3;
            c.track_direct_field_writes = false;
            c.render_interpolation = true;
            c.single_detect = true;
            return c;
        }
        // 2. High-stability stacking, heavy mass ratios, and multi-island scenes.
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
        // 3. High-throughput large-scale dynamic worlds with SIMD contact packets.
        static Config high_throughput() {
            Config c = game_default();
            c.simd_contacts = true;
            c.graph_colored_simd = true;
            c.velocity_tolerance = 0.001f;
            return c;
        }
    };
    World() : World(Config{}) {}
    explicit World(const Config &config) : config_(config) {}
    BodyBuilder create_body() { return BodyBuilder(*this); }
    DistanceJoint &add_distance_joint(Body &a, Body &b, float length) {
        require_unlocked();
        auto joint = std::make_unique<DistanceJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->length = length;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return *joints_.back();
    }
    SpringJoint &add_spring_joint(Body &a, Body &b, float length, float stiffness = 0.5f) {
        require_unlocked();
        auto joint = std::make_unique<SpringJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->length = length;
        joint->spring_stiffness = stiffness;
        SpringJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return ref;
    }
    // Hinge with per-body local anchors (offsets from each body origin).
    HingeJoint &add_hinge_joint(Body &a, Body &b, Vec2 anchor_a = {}, Vec2 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<HingeJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        // The limits and the motor are measured from the pose the joint was
        // created in, so a fresh hinge reads angle 0.
        joint->reference_angle = b.transform.angle - a.transform.angle;
        HingeJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return ref;
    }
    // Hinge pinned at one shared world point: the local anchors are derived so
    // both bodies rotate about that exact point.
    HingeJoint &add_hinge_joint_at(Body &a, Body &b, Vec2 world_point) {
        return add_hinge_joint(a, b, to_local(a, world_point), to_local(b, world_point));
    }
    PrismaticJoint &add_prismatic_joint(Body &a, Body &b, Vec2 local_axis_a = {1, 0},
                                        Vec2 anchor_a = {}, Vec2 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<PrismaticJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        const float len = local_axis_a.length();
        joint->local_axis_a = len > 1e-6f ? local_axis_a / len : Vec2{1, 0};
        joint->reference_angle = b.transform.angle - a.transform.angle;
        joint->collide_connected = false;
        PrismaticJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return ref;
    }
    PrismaticJoint &add_prismatic_joint_at(Body &a, Body &b, Vec2 world_point, Vec2 world_axis) {
        const Vec2 local_ax = rotate(world_axis, inverse(Rot(a.transform.angle)));
        return add_prismatic_joint(a, b, local_ax, to_local(a, world_point),
                                   to_local(b, world_point));
    }
    WeldJoint &add_weld_joint(Body &a, Body &b, Vec2 anchor_a = {}, Vec2 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<WeldJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        joint->reference_angle = b.transform.angle - a.transform.angle;
        joint->collide_connected = false;
        WeldJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return ref;
    }
    WeldJoint &add_weld_joint_at(Body &a, Body &b, Vec2 world_point) {
        return add_weld_joint(a, b, to_local(a, world_point), to_local(b, world_point));
    }
    WheelJoint &add_wheel_joint(Body &a, Body &b, Vec2 local_axis_a = {0, 1},
                                Vec2 anchor_a = {}, Vec2 anchor_b = {}) {
        require_unlocked();
        auto joint = std::make_unique<WheelJoint>();
        joint->a = &a;
        joint->b = &b;
        joint->anchor_a = anchor_a;
        joint->anchor_b = anchor_b;
        const float len = local_axis_a.length();
        joint->local_axis_a = len > 1e-6f ? local_axis_a / len : Vec2{0, 1};
        joint->collide_connected = false;
        WheelJoint &ref = *joint;
        joints_.push_back(std::move(joint));
        joint_filter_dirty_ = true;
        return ref;
    }
    WheelJoint &add_wheel_joint_at(Body &a, Body &b, Vec2 world_point, Vec2 world_axis) {
        const Vec2 local_ax = rotate(world_axis, inverse(Rot(a.transform.angle)));
        return add_wheel_joint(a, b, local_ax, to_local(a, world_point),
                               to_local(b, world_point));
    }
    // Engine integration uses stable heap-owned bodies and fixtures. Mutations
    // are rejected while callbacks/solving are active.
    bool locked() const { return locked_; }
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
        broadphase_dirty_ = true; // The body's proxy set changed.
        all_sleeping_ = false;
        // Box2D-style ResetMassData: density-weighted mass, centroid and
        // inertia of the whole compound outline.
        if (body.auto_mass)
            body.reset_mass_data();
        return result;
    }
    void destroy_fixture(Fixture &fixture) {
        require_unlocked();
        // The fixture owns itself through the body's `unique_ptr` list, so the
        // erase below frees it. Everything after that point has to work off the
        // owner, not off the fixture: reaching back through `fixture.body` would
        // read a freed object.
        Body *const body = fixture.body;
        // The body's neighbours still have to be re-solved -- they lost a
        // contact -- but the body itself must come out of this with the sleep
        // state it went in with. A fixture edit is not a reason for a sleeping
        // body to start moving again, and callers that suspend a body by
        // destroying its fixtures snapshot that state right afterwards.
        wake_neighbors(*body, /*wake_self=*/false);
        // Only this fixture's contacts go. Everything the body is not touching
        // keeps its manifolds and its accumulated impulses, so destroying one
        // object no longer makes every other stack in the world re-solve from
        // zero -- which is what a blanket `contact_cache_.clear()` did. The
        // constraint's key carries the two fixture addresses, so a fixture is
        // identified there exactly.
        const auto owner = reinterpret_cast<std::uintptr_t>(&fixture);
        drop_constraints_for([&](const Constraint &c) {
            return c.key[2] == owner || c.key[3] == owner;
        });
        contact_cache_.erase_if([&](const ContactKey &key, const CachedContact &) {
            return key[2] == owner || key[3] == owner;
        });
        forget_contacts(&fixture);
        auto &fixtures = body->fixtures;
        std::erase_if(fixtures, [&](const auto &p) { return p.get() == &fixture; });
        if (body->auto_mass)
            body->reset_mass_data();
        // The body's proxy set changed, so only this body is re-filed; the
        // obstacle index notices a changed fixture list on its own.
        reindex_body(*body);
        all_sleeping_ = false;
    }
    // A handle to a body that survives the body's own destruction. The slot is
    // reused, so the index alone is not an identity: the generation is what
    // makes a stale handle detectable instead of silently naming whichever body
    // took the slot over.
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
    // The body a handle names, or nullptr if the handle predates a destroy.
    Body *body(BodyId handle) {
        if (!alive(handle))
            return nullptr;
        return identities_[handle.index].body;
    }
    const Body *body(BodyId handle) const {
        if (!alive(handle))
            return nullptr;
        return identities_[handle.index].body;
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
    void destroy_joint(DistanceJoint &joint) {
        require_unlocked();
        wake_neighbors(*joint.a);
        wake_neighbors(*joint.b);
        std::erase_if(joints_, [&](const auto &p) { return p.get() == &joint; });
        joint_filter_dirty_ = true;
        all_sleeping_ = false;
    }
    void destroy_body(Body &body) {
        require_unlocked();
        wake_neighbors(body);
        const auto it = std::find_if(bodies_.begin(), bodies_.end(),
                                     [&](const auto &p) { return p.get() == &body; });
        if (it == bodies_.end())
            return;
        const std::size_t index = std::size_t(it - bodies_.begin());
        const std::size_t last = bodies_.size() - 1;
        const Body *dead = &body;
        identities_[body.identity_slot].body = nullptr;
        free_identities_.push_back(body.identity_slot);
        // 1. Contacts, cached manifolds, accumulated impulses and joints that
        //    touch this body -- and nothing else. The work, and the disturbance,
        //    is confined to this body's neighbourhood.
        drop_constraints_for(
            [&](const Constraint &c) { return c.a == dead || c.b == dead; });
        contact_cache_.erase_if([&](const ContactKey &key, const CachedContact &) {
            return key[0] == reinterpret_cast<std::uintptr_t>(dead) ||
                   key[1] == reinterpret_cast<std::uintptr_t>(dead);
        });
        std::erase_if(joints_, [&](const auto &p) { return p->a == dead || p->b == dead; });
        joint_filter_dirty_ = true;
        dynamic_bodies_dirty_ = true;
        for (auto &fixture : body.fixtures)
            forget_contacts(fixture.get());
        // 2. Triggers, whose keys are slots: the pairs this body was in are over,
        //    and every pair the body that takes its slot was in moves with it.
        std::vector<std::uint64_t> remapped;
        remapped.reserve(active_triggers_.size());
        for (auto key : active_triggers_) {
            const auto [i, j] = unpack_key(key);
            if (i == index || j == index) {
                if (on_trigger)
                    emit_trigger(*bodies_[i], *bodies_[j], false);
                continue;
            }
            const std::size_t a = i == last ? index : i, b = j == last ? index : j;
            remapped.push_back(pair_key(std::min(a, b), std::max(a, b)));
        }
        std::sort(remapped.begin(), remapped.end());
        remapped.erase(std::unique(remapped.begin(), remapped.end()), remapped.end());
        active_triggers_ = std::move(remapped);
        // 3. Broad phase. The destroyed body leaves the tree and every partner
        //    list; the body that moves into the freed slot has its proxies
        //    re-pointed rather than rebuilt, and its own partner list carried
        //    over. Both halves are proportional to the two bodies involved, where
        //    the previous `broadphase_dirty_ = true` re-filed and re-paired the
        //    whole world.
        const std::vector<std::size_t> dead_partners = list_or_empty(neighbors_, index);
        const std::vector<std::size_t> dead_fat = list_or_empty(fat_neighbors_, index);
        std::vector<std::size_t> moved_partners;
        std::vector<std::size_t> moved_fat;
        drop_body_proxies(index);
        drop_obstacle_proxies(index);
        if (index != last) {
            // Re-point the moved body's proxies at the freed slot. The proxies
            // themselves stay where they are in both trees: only the body they
            // name changes, which is what keeps this a local edit.
            if (const std::uint32_t *first = at_or_null(body_first_proxy_, last))
                for (std::uint32_t p = *first; p != kNoFixture; p = proxies_[p].next)
                    proxies_[p].body = std::uint32_t(index);
            if (const std::uint32_t *first = at_or_null(obstacle_first_proxy_, last))
                for (std::uint32_t p = *first; p != kNoFixture; p = obstacle_proxies_[p].next)
                    obstacle_proxies_[p].body = std::uint32_t(index);
            moved_partners = list_or_empty(neighbors_, last);
            std::erase(moved_partners, index);
            moved_fat = list_or_empty(fat_neighbors_, last);
            std::erase(moved_fat, index);
        }
        for (std::size_t other : dead_partners)
            erase_sorted(neighbors_[other], index);
        for (std::size_t other : dead_fat)
            erase_sorted(fat_neighbors_[other], index);
        if (index != last) {
            for (std::size_t other : moved_partners) {
                erase_sorted(neighbors_[other], last);
                insert_sorted(neighbors_[other], index);
            }
            for (std::size_t other : moved_fat) {
                erase_sorted(fat_neighbors_[other], last);
                insert_sorted(fat_neighbors_[other], index);
            }
        }
        broadphase_candidate_count_ -= dead_partners.size();
        // 4. The body and every per-slot view of it. Anything that is not moved
        //    here would keep the destroyed body's snapshot and report the body
        //    that took the slot over as edited on the next scan.
        bodies_[index]->mutation_log_ = nullptr;
        bodies_[index] = std::move(bodies_[last]);
        bodies_.pop_back();
        if (index != last)
            bodies_[index]->slot = std::uint32_t(index);
        if (external_mutations_)
            external_mutations_->clear();
        engine_mutations_.clear();
        move_slot(body_first_proxy_, index, last);
        move_slot(body_bounds_, index, last);
        move_slot(body_radius_, index, last);
        move_slot(sync_transform_, index, last);
        move_slot(sync_type_, index, last);
        move_slot(sync_hash_, index, last);
        move_slot(sync_default_, index, last);
        move_slot(sync_sleeping_, index, last);
        move_slot(sync_fixtures_, index, last);
        move_slot(edit_states_, index, last);
        move_slot(edit_fixtures_, index, last);
        move_slot(dirty_stamp_, index, last);
        move_slot(neighbors_, index, last);
        move_slot(fat_neighbors_, index, last);
        move_adaptive_slot(index, last);
        // The views only exist once the broad phase has been synced. Writing the
        // moved body's partner list into a view that was never built is what a
        // body destroyed out of a freshly built scene would do.
        if (index != last && index < neighbors_.size())
            neighbors_[index] = std::move(moved_partners);
        if (index != last && index < fat_neighbors_.size())
            fat_neighbors_[index] = std::move(moved_fat);
        move_slot(pair_stamp_, index, last);
        move_slot(member_stamp_, index, last);
        move_slot(query_stamp_, index, last);
        move_slot(obstacle_first_proxy_, index, last);
        move_slot(obstacle_transform_, index, last);
        move_slot(obstacle_types_, index, last);
        move_slot(obstacle_fixtures_, index, last);
        for (std::size_t k = 0; k < obstacle_dirty_slots_.size();) {
            if (obstacle_dirty_slots_[k] == index) {
                obstacle_dirty_slots_[k] = obstacle_dirty_slots_.back();
                obstacle_dirty_slots_.pop_back();
            } else {
                if (obstacle_dirty_slots_[k] == last)
                    obstacle_dirty_slots_[k] = index;
                ++k;
            }
        }
        all_sleeping_ = false;
        static_bvh_dirty_ = true;
        nonstatic_slots_valid_ = false;
        // destroyed body's handle expires; the survivor keeps its identity.
        compact_proxies_if_needed();
        // Slot-indexed views that are cheaper to invalidate than to move: the CCD
        // collider list holds Fixture pointers, and the next contact build must
        // not take the "nothing changed" shortcut past a body that is gone.
        ccd_view_invalid_ = true;
        refresh_stamp_.clear();
        moved_bodies_.clear();
        affected_pairs_.clear();
        velocity_geometry_.clear();
        dirty_bodies_.clear();
    }
    void step(float dt = -1.0f) {
        if (dt < 0)
            dt = config_.fixed_timestep;
        if (!std::isfinite(dt) || dt <= 0)
            return;
        require_unlocked();
        struct Lock {
            bool &flag;
            Lock(bool &f) : flag(f) { flag = true; }
            ~Lock() { flag = false; }
        } lock(locked_);
        contact_rotations_.resize(bodies_.size());
        step_statistics_ = StepStatistics{};
        contact_build_ran_ = false;
        any_dynamic_awake_this_step_ = false;
        // Everything below may move a body. Nothing has moved yet, so this is
        // also the point at which a public write made between two steps becomes
        // visible to the broad-phase snapshot scan.
        ++motion_epoch_;
        // New step, new hash epoch: every shape is hashed at most once from here
        // until the next step, however many contacts reference it.
        ++hash_epoch_;
        if (config_.adaptive.enabled || config_.render_interpolation)
            capture_prev_transforms();
        refresh_joint_filter();
        auto cache_start = detail_clock();
        invalidate_edited_contacts();
        for (auto i : dirty_bodies_) {
            ccd_pending_edits_.mark(std::uint32_t(i));
            ccd_static_edited_ |= bodies_[i]->type == BodyType::Static;
        }
        step_statistics_.cache_ms += milliseconds(cache_start);
        // Sub-stepping splits the frame into `substeps` integration/solve
        // windows of dt/substeps each. The persistent contact cache and the
        // accumulated impulses carry from one window to the next exactly as
        // they carry between frames, so every window warm starts from the
        // equilibrium its predecessor reached. `Config::substeps` defaults to
        // 1, matching an explicit single-window step bit for bit.
        const int substeps = config_.adaptive.enabled
                                 ? std::clamp(config_.adaptive.fast_substeps, 1, kMaxSubsteps)
                                 : std::clamp(config_.substeps, 1, kMaxSubsteps);
        const float window = dt / float(substeps);
        if (all_sleeping_ && joints_.empty() && !joint_filter_changed_ && !contact_filter &&
            !broadphase_dirty_ && !contacts_stale_ && dirty_bodies_.empty() &&
            active_constraints_.empty() && built_body_count_ == bodies_.size() &&
            built_joint_count_ == 0 && sleep_body_count_ == bodies_.size() &&
            sleep_constraint_count_ == constraints_.size() && sleep_joint_count_ == 0 &&
            window == built_dt_ && !built_with_filter_) {
            if (advance_sleeping_world(window, substeps)) {
                step_statistics_.unchanged_contact_steps =
                    ((config_.lightweight_substeps || config_.single_detect) && substeps > 1) ? 1u : std::size_t(substeps);
                if (idle_movers_.empty()) step_statistics_.stationary_steps = std::size_t(substeps);
                step_statistics_.constraints = constraints_.size();
                step_statistics_.active_constraints = 0;
                step_statistics_.solver_islands = 0;
                step_statistics_.sleep_groups = cached_sleep_groups_;
                ccd_statistics_ = {};
                ccd_statistics_.advanced_time = dt;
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
        if (on_post_solve)
            dispatch_post_solve();
        evaluate_breakable_joints(window);
        auto sleep_start = detail_clock();
        update_sleep();
        step_statistics_.sleeping_ms += milliseconds(sleep_start);
        // Record the state this step ended in. Next step anything that differs
        // from it was written from outside the engine.
        if (config_.track_direct_field_writes)
            capture_edit_state();
        if (external_mutations_)
            external_mutations_->clear();
        // Only a step that rebuilt contacts can have made the persistent cache
        // stale. A step that reused them leaves the cache exactly as it was,
        // which is what makes a long resting stretch cost nothing.
        if (contact_build_ran_)
            save_constraints(window);
        simulation_time_ += dt;
    }

    void set_solver_iterations(int iterations) {
        config_.solver_iterations = std::max(1, iterations);
    }
    std::function<bool(const Fixture &, const Fixture &)> contact_filter;
    std::function<void(Fixture &, Fixture &, bool)> on_contact;
    const CcdStatistics &ccd_statistics() const { return ccd_statistics_; }
    std::size_t body_count() const { return bodies_.size(); }
    std::size_t joint_count() const { return joints_.size(); }
    const Config &config() const { return config_; }
    Config &mutable_config() { return config_; }
    void set_simulation_time(double t) noexcept { simulation_time_ = t; }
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
        Vec2 local_a{}, local_b{};
        float normal_impulse{}, tangent_impulse{}, target{};
        std::uint32_t feature{};
    };
    struct SnapshotCachedContact {
        std::uint32_t id_a{}, id_b{};
        std::uint64_t gen_a{}, gen_b{};
        std::uint32_t fixture_a{0xffffffffu}, fixture_b{0xffffffffu};
        float dt{};
        Vec2 normal{}, local_normal{};
        float friction{};
        std::uint8_t count{};
        SnapshotContactPoint points[2]{};
    };
    std::vector<SnapshotCachedContact> export_cached_contacts_for_snapshot() const {
        std::vector<SnapshotCachedContact> out;
        out.reserve(contact_cache_.size());
        auto find_fixture_idx = [](const Body &body, std::uintptr_t token, bool is_default) -> std::uint32_t {
            if (is_default || token == 0)
                return 0xffffffffu;
            for (std::size_t k = 0; k < body.fixtures.size(); ++k)
                if (reinterpret_cast<std::uintptr_t>(body.fixtures[k].get()) == token)
                    return static_cast<std::uint32_t>(k);
            return 0xfffffffeu;
        };
        contact_cache_.each([&](const ContactKey &key, const CachedContact &cc) {
            if (!cc.c.a || !cc.c.b || cc.c.count <= 0 || cc.c.count > 2)
                return;
            const BodyId ida = id(*cc.c.a);
            const BodyId idb = id(*cc.c.b);
            if (!ida.valid() || !idb.valid())
                return;
            const std::uint32_t fa = find_fixture_idx(*cc.c.a, key[2], cc.c.default_a);
            const std::uint32_t fb = find_fixture_idx(*cc.c.b, key[3], cc.c.default_b);
            if (fa == 0xfffffffeu || fb == 0xfffffffeu)
                return;
            SnapshotCachedContact sc{};
            sc.id_a = ida.index;
            sc.gen_a = ida.generation;
            sc.id_b = idb.index;
            sc.gen_b = idb.generation;
            sc.fixture_a = fa;
            sc.fixture_b = fb;
            sc.dt = cc.dt;
            sc.normal = cc.c.normal;
            sc.local_normal = cc.c.local_normal;
            sc.friction = cc.c.friction;
            sc.count = static_cast<std::uint8_t>(cc.c.count);
            for (int k = 0; k < cc.c.count; ++k) {
                sc.points[k] = {cc.points[k].local_a, cc.points[k].local_b,
                                cc.points[k].normal_impulse, cc.points[k].tangent_impulse,
                                cc.points[k].target, static_cast<std::uint32_t>(cc.points[k].feature)};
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
            if (!a || !b || sc.count == 0 || sc.count > 2)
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
            std::size_t hint = std::size_t(-1);
            auto &cc = contact_cache_.acquire(key, hint);
            cc = CachedContact{};
            cc.c.key = key;
            cc.c.a = a;
            cc.c.b = b;
            cc.c.default_a = (fa == nullptr);
            cc.c.default_b = (fb == nullptr);
            cc.c.normal = sc.normal;
            cc.c.local_normal = sc.local_normal;
            cc.c.friction = sc.friction;
            cc.c.count = sc.count;
            cc.c.event_contact = false;
            cc.dt = sc.dt;
            cc.generation = cache_generation_;
            cc.shape_hash_a = 0;
            cc.shape_hash_b = 0;
            for (int k = 0; k < sc.count; ++k) {
                cc.points[k] = {sc.points[k].local_a, sc.points[k].local_b,
                                sc.points[k].normal_impulse, sc.points[k].tangent_impulse,
                                sc.points[k].target, static_cast<unsigned>(sc.points[k].feature)};
            }
        }
    }
    void invalidate_cached_contacts_for_restore() {
        contact_cache_.clear();
        constraints_.clear();
        active_constraints_.clear();
        points_.clear();
        pair_hints_.clear();
        contacts_stale_ = true;
        broadphase_dirty_ = true;
        all_sleeping_ = false;
        edit_states_full_dirty_ = true;
        edit_registry_covers_sync_ = false;
    }
    void sync_edit_baseline_after_restore() {
        if (config_.track_direct_field_writes)
            capture_edit_state();
        if (external_mutations_)
            external_mutations_->clear();
        edit_registry_covers_sync_ = false;
    }
    std::size_t broadphase_candidate_count() const { return broadphase_candidate_count_; }    // Broad phase accelerated queries. Both refresh the tree first, so they see
    // public transform edits without requiring a step.
    // Optional query filter predicate: return true to include `(body, fixture)`
    // (`fixture` is nullptr for default-shape bodies).
    using QueryFilter = std::function<bool(const Body &, const Fixture *)>;

    // Run read-only queries against one synchronized pose. Do not write public
    // body/fixture fields from the callback; structural mutations are locked.
    class QueryBatch {
      public:
        QueryBatch(const QueryBatch &) = delete;
        QueryBatch &operator=(const QueryBatch &) = delete;
        std::vector<Body *> query_aabb(const AABB &area, const QueryFilter &filter = {}) const {
            return world_.query_aabb_impl(area, false, filter);
        }
        std::optional<RaycastHit> raycast(Vec2 origin, Vec2 direction,
                float distance = std::numeric_limits<float>::max(),
                const QueryFilter &filter = {}) const {
            return world_.raycast_impl(origin, direction, distance, false, filter);
        }
        std::optional<ShapeCastHit> shape_cast(const Shape &shape, Transform start,
                Vec2 translation, float max_fraction = 1.0f, const Body *ignore = nullptr,
                const QueryFilter &filter = {}) const {
            return world_.shape_cast_impl(shape, start, translation, max_fraction, ignore, false,
                                          filter);
        }
        std::optional<ClosestPointHit> closest_point(Vec2 point,
                float max_distance = std::numeric_limits<float>::max(),
                const Body *ignore = nullptr, const QueryFilter &filter = {}) const {
            return world_.closest_point_impl(point, max_distance, ignore, false, filter);
        }
      private:
        friend class World;
        explicit QueryBatch(const World &world) : world_(world) {}
        const World &world_;
    };
    template<class Callback> void query_batch(Callback &&callback) {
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
    std::optional<RaycastHit> raycast(Vec2 origin, Vec2 direction,
            float distance = std::numeric_limits<float>::max(),
            const QueryFilter &filter = {}) const {
        return raycast_impl(origin, direction, distance, true, filter);
    }
    std::optional<ShapeCastHit> shape_cast(const Shape &shape, Transform start,
            Vec2 translation, float max_fraction = 1.0f, const Body *ignore = nullptr,
            const QueryFilter &filter = {}) const {
        return shape_cast_impl(shape, start, translation, max_fraction, ignore, true, filter);
    }
    std::optional<ClosestPointHit> closest_point(Vec2 point,
            float max_distance = std::numeric_limits<float>::max(),
            const Body *ignore = nullptr, const QueryFilter &filter = {}) const {
        return closest_point_impl(point, max_distance, ignore, true, filter);
    }
    // P4: Read-only rendering interpolation between previous and current step
    // poses (shortest-arc rotation). Physics code never calls this method;
    // `Body::transform` remains the sole physical ground truth.
    Transform sample_transform(const Body &body, float alpha) const {
        const float t = std::clamp(alpha, 0.0f, 1.0f);
        if (body.slot >= prev_transforms_.size())
            return body.transform;
        const Transform &a = prev_transforms_[body.slot];
        const Transform &b = body.transform;
        constexpr float kPi = 3.14159265358979323846f;
        constexpr float kTwoPi = 2.0f * kPi;
        float diff = std::fmod(b.angle - a.angle, kTwoPi);
        if (diff > kPi) diff -= kTwoPi;
        if (diff < -kPi) diff += kTwoPi;
        return Transform{a.position + (b.position - a.position) * t, a.angle + diff * t};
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
        sets.active.reserve(bodies_.size());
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

    std::function<void(Body &, Body &, bool)> on_trigger;

  private:
    core::CollisionMatrix collision_matrix_{};
    void evaluate_breakable_joints(float dt) {
        if (joints_.empty() || dt <= 0.0f)
            return;
        bool any_broken = false;
        for (auto &jp : joints_) {
            if (!jp || jp->broken) continue;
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
            all_sleeping_ = false;
        }
    }
#define BUTTER_PHYSICS2D_WORLD_IMPL
#include "butter/physics2d/detail/world_step.h"
#include "butter/physics2d/detail/world_contacts.h"
#include "butter/physics2d/detail/world_solver.h"
#include "butter/physics2d/detail/world_direct.h"
#include "butter/physics2d/detail/world_broadphase.h"
#include "butter/physics2d/detail/world_adaptive.h"
#include "butter/physics2d/detail/support_load.h"
#undef BUTTER_PHYSICS2D_WORLD_IMPL
};

inline Body &BodyBuilder::build() {
    auto body = world_.allocate_body();
    body->type = type_;
    body->transform = {position_, angle_};
    body->velocity = velocity_;
    body->mass = type_ != BodyType::Dynamic ? 0.0f : mass_;
    body->inverse_mass = body->mass > 0 ? 1.0f / body->mass : 0.0f;
    body->shape = std::move(shape_);
    body->material = material_;
    body->trigger = trigger_;
    body->bullet = bullet_;
    body->angular_velocity = angular_velocity_;
    body->collision_group = group_;
    body->collision_mask = mask_;
    if (body->type != BodyType::Dynamic) {
        body->inertia = body->inverse_inertia = 0;
        body->local_center = {};
        body->auto_mass = false;
        return world_.add_body(std::move(body));
    }
    // Inertia and the centroid come from the actual outline. A shared
    // "point mass at the origin" inertia made rotation depend only on mass:
    // a small circle and a large square span up identically.
    MassData data = mass_data(body->shape, density_ > 0 ? density_ : 1.0f);
    if (density_ > 0 && data.mass > 0) {
        body->mass = data.mass;
        body->inverse_mass = 1.0f / body->mass;
    } else if (data.mass > 0) {
        // Keep the requested mass and scale the outline's inertia with it.
        data.inertia *= body->mass / data.mass;
    }
    body->inertia = data.inertia;
    body->inverse_inertia = body->inertia > 0 ? 1.0f / body->inertia : 0.0f;
    body->local_center = data.center;
    body->auto_mass = false; // Builder mass properties are explicit.
    return world_.add_body(std::move(body));
}

} // namespace butter::physics2d
