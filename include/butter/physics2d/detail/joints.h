#pragma once

#include "butter/physics2d/detail/body.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace butter::physics2d {

// Snapshot of everything a joint's velocity-phase geometry is derived from.
//
// The velocity phase only writes velocities: it never moves a body, and
// integration runs after it. The world anchors, the lever arms, the constraint
// axis and the effective masses a joint builds are therefore identical on
// every solver iteration, and rebuilding them meant paying two sine/cosine
// pairs, a square root and the effective-mass assembly per joint per iteration
// to arrive at numbers that had not changed.
//
// It is deliberately a comparison of the inputs themselves rather than a
// revision counter. The engine's own position integration writes `transform`
// directly and so does not move `transform_version`, and `set_mass_data()`
// moves no counter at all. Comparing the values that were actually used is
// correct for every write path.
//
// The two derived flags belong in the key just as much as the geometry does.
// `movable_*` comes from `is_dynamic()` (which reads the sleeping flag) and the
// inverse inertia is suppressed by `fixed_rotation`; a body that *wakes* or has
// its rotation unlocked changes neither its position nor its angle, so a
// transform-only key would hand the solver a stale entry that declares both
// endpoints immovable and leave the joint inert for the rest of the run.
struct JointGeometryKey {
    Vec2 position_a{}, position_b{};
    Vec2 anchor_a{}, anchor_b{};
    Vec2 local_center_a{}, local_center_b{};
    float angle_a{}, angle_b{};
    float inverse_mass_a{}, inverse_mass_b{};
    float inverse_inertia_a{}, inverse_inertia_b{};
    bool movable_a{}, movable_b{};
    bool fixed_a{}, fixed_b{};

    void capture(const Body *a, const Body *b, Vec2 local_anchor_a, Vec2 local_anchor_b) {
        position_a = a ? a->transform.position : Vec2{};
        position_b = b ? b->transform.position : Vec2{};
        angle_a = a ? a->transform.angle : 0;
        angle_b = b ? b->transform.angle : 0;
        anchor_a = local_anchor_a;
        anchor_b = local_anchor_b;
        local_center_a = a ? a->local_center : Vec2{};
        local_center_b = b ? b->local_center : Vec2{};
        inverse_mass_a = a ? a->inverse_mass : 0;
        inverse_mass_b = b ? b->inverse_mass : 0;
        inverse_inertia_a = a ? a->inverse_inertia : 0;
        inverse_inertia_b = b ? b->inverse_inertia : 0;
        movable_a = a && a->is_dynamic();
        movable_b = b && b->is_dynamic();
        fixed_a = a && a->fixed_rotation;
        fixed_b = b && b->fixed_rotation;
    }
    bool matches(const Body *a, const Body *b, Vec2 local_anchor_a, Vec2 local_anchor_b) const {
        if (!a || !b)
            return false;
        return position_a == a->transform.position && position_b == b->transform.position &&
               angle_a == a->transform.angle && angle_b == b->transform.angle &&
               anchor_a == local_anchor_a && anchor_b == local_anchor_b &&
               local_center_a == a->local_center && local_center_b == b->local_center &&
               inverse_mass_a == a->inverse_mass && inverse_mass_b == b->inverse_mass &&
               inverse_inertia_a == a->inverse_inertia && inverse_inertia_b == b->inverse_inertia &&
               movable_a == a->is_dynamic() && movable_b == b->is_dynamic() &&
               fixed_a == a->fixed_rotation && fixed_b == b->fixed_rotation;
    }
};

enum class JointKind : std::uint8_t {
    Distance = 0,
    Hinge = 1,
    Prismatic = 2,
    Weld = 3,
    Wheel = 4
};

struct DistanceJoint {
    Body *a{};
    Body *b{};
    float length{1};
    float stiffness{1}; // Projection fraction for legacy distance joints.
    Vec2 anchor_a{}, anchor_b{};
    float spring_stiffness{0}, damping{0};
    bool collide_connected{true};
    JointKind kind{JointKind::Distance};
    std::uint64_t user_data{};
    // Breakable joint state & thresholds (0 = unbreakable).
    float break_force{0.0f};
    float break_torque{0.0f};
    float damage{0.0f};
    float max_damage{0.0f};
    bool broken{false};
    float last_impulse{0.0f};
    float last_torque_impulse{0.0f};
    virtual ~DistanceJoint() = default;
    virtual float reaction_force(float dt) const noexcept {
        return dt > 0.0f ? std::abs(last_impulse) / dt : 0.0f;
    }
    virtual float reaction_torque(float dt) const noexcept {
        return dt > 0.0f ? std::abs(last_torque_impulse) / dt : 0.0f;
    }
    virtual std::uint8_t save_solver_state(float out[8]) const noexcept {
        out[0] = last_impulse;
        out[1] = last_torque_impulse;
        return 2;
    }
    virtual void load_solver_state(const float *in, std::uint8_t count) noexcept {
        if (count >= 2) {
            last_impulse = in[0];
            last_torque_impulse = in[1];
        }
    }
    DistanceJoint &set_break_force(float f) noexcept { break_force = std::max(0.0f, f); return *this; }
    DistanceJoint &set_break_torque(float t) noexcept { break_torque = std::max(0.0f, t); return *this; }
    DistanceJoint &set_max_damage(float d) noexcept { max_damage = std::max(0.0f, d); return *this; }
    // Warm starting hook, run once per step in the velocity phase.
    virtual void warm_start() {
        last_impulse = 0.0f;
        last_torque_impulse = 0.0f;
    }
    // Velocity phase, run before positions are integrated. Solving here is what
    // keeps a joint from injecting energy: the position update then uses a
    // velocity that already satisfies the constraint, exactly like the contact
    // solver does.
    virtual void solve(float dt) {
        // Every geometric term below is a function of the two transforms only,
        // and the velocity phase never touches a transform: integration runs
        // after it. The cache therefore holds for `warm_start()` and for all
        // `solver_iterations` calls, and only the velocity terms are re-read.
        const AnchorGeometry &g = anchor_geometry();
        if (!g.usable)
            return;
        const Vec2 va =
            a->velocity + Vec2{-a->angular_velocity * g.ra.y, a->angular_velocity * g.ra.x};
        const Vec2 vb =
            b->velocity + Vec2{-b->angular_velocity * g.rb.y, b->angular_velocity * g.rb.x};
        float impulse = -(vb - va).dot(g.direction) / g.effective_inverse_mass;
        if (spring_stiffness > 0 && dt > 0) {
            const float gamma = 1.0f / (dt * (damping + dt * spring_stiffness));
            impulse = -((vb - va).dot(g.direction) +
                        (g.distance - length) * dt * spring_stiffness * gamma) /
                      (g.effective_inverse_mass + gamma);
        }
        last_impulse += impulse;
        if (a->is_dynamic()) {
            a->velocity -= g.direction * impulse * a->inverse_mass;
            a->angular_velocity -= g.lever_a * impulse * a->inverse_inertia;
        }
        if (b->is_dynamic()) {
            b->velocity += g.direction * impulse * b->inverse_mass;
            b->angular_velocity += g.lever_b * impulse * b->inverse_inertia;
        }
    }
    // Position phase, run after positions are integrated.
    virtual void solve_position(float dt) {
        if (!a || !b)
            return;
        if (spring_stiffness > 0)
            return;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 anchor_world_a = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 anchor_world_b = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = anchor_world_a - a->center_of_mass(rot_a);
        const Vec2 rb = anchor_world_b - b->center_of_mass(rot_b);
        const Vec2 delta = anchor_world_b - anchor_world_a;
        const float d = delta.length();
        if (d < 1.0e-6f)
            return;
        const Vec2 n = delta / d;
        const float ca = ra.cross(n), cb = rb.cross(n);
        const float inv = a->inverse_mass + b->inverse_mass + ca * ca * a->inverse_inertia +
                          cb * cb * b->inverse_inertia;
        if (inv <= 0)
            return;
        const float correction = (d - length) * stiffness / inv;
        if (a->is_dynamic()) {
            a->transform.position += n * correction * a->inverse_mass;
            a->rotate_by(ca * correction * a->inverse_inertia);
        }
        if (b->is_dynamic()) {
            b->transform.position -= n * correction * b->inverse_mass;
            b->rotate_by(-cb * correction * b->inverse_inertia);
        }
        // The position pass moves the bodies, so anything built from the old
        // transforms -- including the parent's velocity cache -- is stale now.
        invalidate_geometry_cache();
    }

  protected:
    // ---- Velocity-phase geometry -------------------------------------------
    // `solve()` runs once per solver iteration, but nothing it reads from the
    // bodies changes during that phase: the velocity pass only writes
    // velocities, and integration happens afterwards. The world anchors, the
    // lever arms, the axis and the effective inverse mass are therefore
    // identical on every iteration. Before this cache existed a hinge chain
    // paid two sine/cosine pairs and a square root per joint per iteration to
    // arrive at the same numbers again.
    //
    struct AnchorGeometry {
        Vec2 ra{}, rb{}, direction{};
        float lever_a{}, lever_b{};
        float distance{};
        float effective_inverse_mass{};
        bool usable{false};
    };
    mutable AnchorGeometry anchor_geometry_{};
    mutable bool anchor_cache_valid_{false};
    mutable JointGeometryKey anchor_cache_key_{};

    const AnchorGeometry &anchor_geometry() const {
        if (anchor_cache_valid_ && anchor_cache_key_.matches(a, b, anchor_a, anchor_b))
            return anchor_geometry_;
        AnchorGeometry built;
        if (a && b) {
            const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
            const Vec2 anchor_world_a = a->transform.position + rotate(anchor_a, rot_a);
            const Vec2 anchor_world_b = b->transform.position + rotate(anchor_b, rot_b);
            // Lever arms are measured from each centroid, not the body origin.
            built.ra = anchor_world_a - a->center_of_mass(rot_a);
            built.rb = anchor_world_b - b->center_of_mass(rot_b);
            const Vec2 delta = anchor_world_b - anchor_world_a;
            built.distance = delta.length();
            if (built.distance >= 1.0e-6f) {
                built.direction = delta / built.distance;
                built.lever_a = built.ra.cross(built.direction);
                built.lever_b = built.rb.cross(built.direction);
                built.effective_inverse_mass =
                    a->inverse_mass + b->inverse_mass +
                    built.lever_a * built.lever_a * a->inverse_inertia +
                    built.lever_b * built.lever_b * b->inverse_inertia;
                // Mirrors the original `if (inv <= 0) return`, including its
                // behaviour on a non-finite value.
                built.usable = !(built.effective_inverse_mass <= 0);
            }
        }
        anchor_geometry_ = built;
        anchor_cache_key_.capture(a, b, anchor_a, anchor_b);
        anchor_cache_valid_ = true;
        return anchor_geometry_;
    }
    void invalidate_geometry_cache() const { anchor_cache_valid_ = false; }
};
struct SpringJoint : DistanceJoint {};

// A revolute (pin) joint. The two local anchors are forced to stay coincident,
// which removes both relative translation degrees of freedom while leaving
// relative rotation free. `anchor_a`/`anchor_b` are offsets from each body
// origin, exactly like DistanceJoint, so the same anchor helpers apply.
//
// The old placeholder (a zero-length distance joint) only removed the radial
// degree of freedom, so a chain was free to swing sideways and stretch. This
// version solves the full 2x2 point-to-point block, so a hinge actually holds,
// and adds the motor and angle limits that a revolute joint is expected to
// have.
struct HingeJoint : DistanceJoint {
    HingeJoint() { kind = JointKind::Hinge; }
    // Relative angle of the reference pose. The motor drives `angle()` towards
    // zero-based values and the limits are measured from here, so a hinge that
    // was just created sits at angle 0.
    float reference_angle{0};
    float motor_speed{0};      // Target relative angular velocity, rad/s.
    float max_motor_torque{0}; // <= 0 leaves the motor off.
    bool enable_limit{false};
    float lower_angle{0}, upper_angle{0};
    // Bias applied to the limit velocity constraint. Full Baumgarte (1) makes
    // a chainjitter; a mild bias plus the positional pass below converges
    // without injecting energy.
    float limit_bias{0.2f};
    // Largest anchor error the position pass corrects in one go.
    float max_position_correction{0.2f};
    // Accumulated impulses, kept across steps for warm starting.
    Vec2 impulse{};
    float motor_impulse{0}, lower_impulse{0}, upper_impulse{0};
    float reaction_force(float dt) const noexcept override {
        return dt > 0.0f ? impulse.length() / dt : 0.0f;
    }
    float reaction_torque(float dt) const noexcept override {
        return dt > 0.0f ? (std::abs(motor_impulse) + std::abs(lower_impulse) + std::abs(upper_impulse)) / dt : 0.0f;
    }
    std::uint8_t save_solver_state(float out[8]) const noexcept override {
        out[0] = impulse.x;
        out[1] = impulse.y;
        out[2] = motor_impulse;
        out[3] = lower_impulse;
        out[4] = upper_impulse;
        return 5;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 5) {
            impulse.x = in[0];
            impulse.y = in[1];
            motor_impulse = in[2];
            lower_impulse = in[3];
            upper_impulse = in[4];
        }
    }

    // Fluent configuration, matching the rest of the library's style. Changing
    // a joint is an external edit, so it wakes the bodies it connects: a joint
    // that is holding a body still would otherwise leave it asleep and ignore
    // the new setting entirely.
    HingeJoint &motor(float speed, float max_torque) {
        motor_speed = speed;
        max_motor_torque = max_torque < 0 ? -max_torque : max_torque;
        wake_bodies();
        return *this;
    }
    HingeJoint &limit(float lower, float upper) {
        enable_limit = true;
        lower_angle = lower < upper ? lower : upper;
        upper_angle = lower < upper ? upper : lower;
        wake_bodies();
        return *this;
    }
    HingeJoint &no_limit() {
        enable_limit = false;
        wake_bodies();
        return *this;
    }
    void wake_bodies() {
        if (a && a->type == BodyType::Dynamic)
            a->wake();
        if (b && b->type == BodyType::Dynamic)
            b->wake();
    }
    // Current relative angle, including the reference pose offset.
    float angle() const {
        if (!a || !b)
            return 0;
        return b->transform.angle - a->transform.angle - reference_angle;
    }
    void warm_start() override {
        // The motor and limit branches below touch `a` and `b` directly, so the
        // null check has to stay here rather than hiding behind `usable`.
        if (!a || !b)
            return;
        // A feature that is switched off must not hand its stale impulse to the
        // warm start, or the body takes one last kick after the user disabled it.
        if (max_motor_torque <= 0)
            motor_impulse = 0;
        if (!enable_limit)
            lower_impulse = upper_impulse = 0;
        const Geometry &g = hinge_geometry();
        if (impulse.x != 0 || impulse.y != 0) {
            if (g.movable_a) {
                a->velocity -= impulse * a->inverse_mass;
                a->angular_velocity -= g.ra.cross(impulse) * g.ia;
            }
            if (g.movable_b) {
                b->velocity += impulse * b->inverse_mass;
                b->angular_velocity += g.rb.cross(impulse) * g.ib;
            }
        }
        if (motor_impulse != 0) {
            a->angular_velocity -= g.ia * motor_impulse;
            b->angular_velocity += g.ib * motor_impulse;
        }
        if (lower_impulse != 0 || upper_impulse != 0) {
            a->angular_velocity += g.ia * (upper_impulse - lower_impulse);
            b->angular_velocity -= g.ib * (upper_impulse - lower_impulse);
        }
    }
    void solve(float dt) override {
        const Geometry &g = hinge_geometry();
        if (!g.usable)
            return;
        // Neither endpoint can take a velocity, so this iteration cannot change
        // anything. Zeroing the accumulators here is the point: an impulse that
        // was accumulated while the pair was movable must not survive into the
        // step where one of them wakes up, or the joint spends it as a kick.
        if (!g.movable_a && !g.movable_b) {
            impulse = {};
            motor_impulse = lower_impulse = upper_impulse = 0;
            return;
        }
        const float inv_dt = dt > 0 ? 1.0f / dt : 0.0f;

        // --- Motor: drive the relative angular velocity, capped by torque. ---
        if (max_motor_torque > 0 && g.axial_mass > 0) {
            const float cdot = b->angular_velocity - a->angular_velocity - motor_speed;
            float delta = -g.axial_mass * cdot;
            const float cap = max_motor_torque * dt;
            const float previous = motor_impulse;
            motor_impulse = std::clamp(previous + delta, -cap, cap);
            delta = motor_impulse - previous;
            if (g.movable_a)
                a->angular_velocity -= g.ia * delta;
            if (g.movable_b)
                b->angular_velocity += g.ib * delta;
        } else {
            motor_impulse = 0;
        }

        // --- Limits: two one-sided angular constraints. ---
        if (enable_limit && g.axial_mass > 0) {
            const float relative = angle();
            // Lower limit: stops the angle from falling below lower_angle.
            float c = relative - lower_angle;
            float cdot = b->angular_velocity - a->angular_velocity;
            float delta = -g.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * limit_bias);
            float previous = lower_impulse;
            lower_impulse = std::max(previous + delta, 0.0f);
            delta = lower_impulse - previous;
            if (g.movable_a)
                a->angular_velocity -= g.ia * delta;
            if (g.movable_b)
                b->angular_velocity += g.ib * delta;
            // Upper limit: stops the angle from rising above upper_angle.
            c = upper_angle - relative;
            cdot = a->angular_velocity - b->angular_velocity;
            delta = -g.axial_mass * (cdot + std::max(c, 0.0f) * inv_dt * limit_bias);
            previous = upper_impulse;
            upper_impulse = std::max(previous + delta, 0.0f);
            delta = upper_impulse - previous;
            if (g.movable_a)
                a->angular_velocity += g.ia * delta;
            if (g.movable_b)
                b->angular_velocity -= g.ib * delta;
        } else {
            lower_impulse = upper_impulse = 0;
        }

        // --- Point-to-point: the 2x2 block over both translation axes. ---
        // Solving the anchor as a block instead of one axis at a time is what
        // makes the hinge hold sideways instead of only radially.
        if (g.inv_det <= 0.0f)
            return;
        const Vec2 cdot = point_velocity(*b, g.rb) - point_velocity(*a, g.ra);
        const float ix = -(g.inv_k11 * cdot.x + g.inv_k12 * cdot.y);
        const float iy = -(g.inv_k12 * cdot.x + g.inv_k22 * cdot.y);
        const Vec2 delta{ix, iy};
        impulse += delta;
        if (g.movable_a) {
            a->velocity -= delta * g.ma;
            a->angular_velocity -= g.ra.cross(delta) * g.ia;
        }
        if (g.movable_b) {
            b->velocity += delta * g.mb;
            b->angular_velocity += g.rb.cross(delta) * g.ib;
        }
    }

    void solve_position_fast() {
        if (!a || !b)
            return;
        const bool movable_a = a->is_dynamic(), movable_b = b->is_dynamic();
        if (!movable_a && !movable_b)
            return;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 point_a = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 point_b = b->transform.position + rotate(anchor_b, rot_b);
        Vec2 separation = point_b - point_a;
        const float error_sq = separation.length_squared();
        if (error_sq <= 1.0e-14f)
            return;
        const Vec2 point = (point_a + point_b) * 0.5f;
        const Vec2 ra = point - a->center_of_mass(rot_a);
        const Vec2 rb = point - b->center_of_mass(rot_b);
        const float ma = movable_a ? a->inverse_mass : 0.0f;
        const float mb = movable_b ? b->inverse_mass : 0.0f;
        const float ia = movable_a && !a->fixed_rotation ? a->inverse_inertia : 0.0f;
        const float ib = movable_b && !b->fixed_rotation ? b->inverse_inertia : 0.0f;
        const float k11 = ma + mb + ia * ra.y * ra.y + ib * rb.y * rb.y;
        const float k12 = -ia * ra.x * ra.y - ib * rb.x * rb.y;
        const float k22 = ma + mb + ia * ra.x * ra.x + ib * rb.x * rb.x;
        const float det = k11 * k22 - k12 * k12;
        if (det <= 1.0e-12f)
            return;
        // Box2D clamps the position error before solving; without it a heavily
        // loaded chain overshoots and oscillates instead of converging.
        const float max_corr = max_position_correction;
        if (error_sq > max_corr * max_corr)
            separation *= max_corr / std::sqrt(error_sq);
        const float scale = -stiffness / det;
        const Vec2 correction{(k22 * separation.x - k12 * separation.y) * scale,
                              (-k12 * separation.x + k11 * separation.y) * scale};
        if (movable_a) {
            a->transform.position -= correction * ma;
            a->rotate_by(-ra.cross(correction) * ia);
        }
        if (movable_b) {
            b->transform.position += correction * mb;
            b->rotate_by(rb.cross(correction) * ib);
        }
    }

    void solve_position(float) override { solve_position_fast(); }

  private:
    // Everything the velocity and position phases share: the anchor geometry,
    // the effective 2x2 mass block and its inverse determinant.
    struct Geometry {
        Vec2 point_a{}, point_b{}, ra{}, rb{};
        float ma{}, mb{}, ia{}, ib{};
        float k11{}, k12{}, k22{}, det{}, inv_det{};
        float inv_k11{}, inv_k12{}, inv_k22{};
        float axial_mass{};
        bool movable_a{}, movable_b{};
        // False only when the joint has no endpoints to solve at all. The
        // degenerate *geometry* case is deliberately not folded in here: the
        // motor and the limits are angular constraints that do not depend on
        // the 2x2 block, so they still have to run when its determinant
        // vanishes. `solve()` keeps its own separate `det` test.
        bool usable{false};
    };
    // The velocity phase freezes the transforms, so the whole 2x2 block -- not
    // just the anchors -- is built once per step and reused by the warm start
    // and by every solver iteration. The key mirrors the one DistanceJoint
    // uses; consult JointGeometryKey for why it compares inputs instead of a
    // revision counter, and why the movability flags have to be part of it.
    mutable Geometry velocity_geometry_{};
    mutable bool velocity_cache_valid_{false};
    mutable JointGeometryKey velocity_cache_key_{};
    const Geometry &hinge_geometry() const {
        if (velocity_cache_valid_ && velocity_cache_key_.matches(a, b, anchor_a, anchor_b))
            return velocity_geometry_;
        if (a && b) {
            velocity_geometry_ = geometry();
            velocity_cache_key_.capture(a, b, anchor_a, anchor_b);
        } else {
            velocity_geometry_ = Geometry{};
        }
        velocity_cache_valid_ = true;
        return velocity_geometry_;
    }
    Geometry geometry() const {
        Geometry g;
        g.usable = true;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        g.point_a = a->transform.position + rotate(anchor_a, rot_a);
        g.point_b = b->transform.position + rotate(anchor_b, rot_b);
        // Solve at the midpoint between the two anchors. They are coincident
        // while the joint holds, so the choice only matters mid-correction.
        const Vec2 point = (g.point_a + g.point_b) * 0.5f;
        // Lever arms from the centroids, so an offset centroid cannot fake a
        // lighter body.
        g.ra = point - a->center_of_mass(rot_a);
        g.rb = point - b->center_of_mass(rot_b);
        g.ma = mass_inv(*a);
        g.mb = mass_inv(*b);
        g.ia = inertia_inv(*a);
        g.ib = inertia_inv(*b);
        g.movable_a = a->is_dynamic();
        g.movable_b = b->is_dynamic();
        g.k11 = g.ma + g.mb + g.ia * g.ra.y * g.ra.y + g.ib * g.rb.y * g.rb.y;
        g.k12 = -g.ia * g.ra.x * g.ra.y - g.ib * g.rb.x * g.rb.y;
        g.k22 = g.ma + g.mb + g.ia * g.ra.x * g.ra.x + g.ib * g.rb.x * g.rb.x;
        g.det = g.k11 * g.k22 - g.k12 * g.k12;
        g.inv_det = g.det > 1.0e-12f ? 1.0f / g.det : 0.0f;
        g.inv_k11 = g.k22 * g.inv_det;
        g.inv_k12 = -g.k12 * g.inv_det;
        g.inv_k22 = g.k11 * g.inv_det;
        g.axial_mass = (g.ia + g.ib) > 0 ? 1.0f / (g.ia + g.ib) : 0.0f;
        return g;
    }
    static float mass_inv(const Body &body) { return body.is_dynamic() ? body.inverse_mass : 0; }
    static float inertia_inv(const Body &body) {
        return body.is_dynamic() && !body.fixed_rotation ? body.inverse_inertia : 0;
    }
    // A sleeping body contributes no velocity, exactly like the contact solver.
    static Vec2 point_velocity(const Body &body, Vec2 r) {
        if (body.type == BodyType::Static || body.sleeping)
            return {};
        return body.velocity + Vec2{-body.angular_velocity * r.y, body.angular_velocity * r.x};
    }
};

// Prismatic (slider) joint: constrains body B to translate along `local_axis_a`
// in body A's frame while locking relative rotation. Supports translation limits
// and a linear motor.
struct PrismaticJoint : DistanceJoint {
    PrismaticJoint() { kind = JointKind::Prismatic; }
    Vec2 local_axis_a{1, 0};
    float reference_angle{0};
    bool enable_limit{false};
    float lower_translation{0}, upper_translation{0};
    bool enable_motor{false};
    float motor_speed{0}, max_motor_force{0};
    float max_position_correction{0.2f};
    float perp_impulse{0}, rot_impulse{0}, motor_impulse{0};
    float lower_impulse{0}, upper_impulse{0};
    std::uint8_t save_solver_state(float out[8]) const noexcept override {
        out[0] = perp_impulse;
        out[1] = rot_impulse;
        out[2] = motor_impulse;
        out[3] = lower_impulse;
        out[4] = upper_impulse;
        return 5;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 5) {
            perp_impulse = in[0];
            rot_impulse = in[1];
            motor_impulse = in[2];
            lower_impulse = in[3];
            upper_impulse = in[4];
        }
    }

    PrismaticJoint &axis(Vec2 local_axis) {
        const float len = local_axis.length();
        local_axis_a = len > 1e-6f ? local_axis / len : Vec2{1, 0};
        wake_bodies();
        return *this;
    }
    PrismaticJoint &limit(float lower, float upper) {
        enable_limit = true;
        lower_translation = lower < upper ? lower : upper;
        upper_translation = lower < upper ? upper : lower;
        wake_bodies();
        return *this;
    }
    PrismaticJoint &no_limit() {
        enable_limit = false;
        lower_impulse = upper_impulse = 0;
        wake_bodies();
        return *this;
    }
    PrismaticJoint &motor(float speed, float max_force) {
        enable_motor = true;
        motor_speed = speed;
        max_motor_force = max_force < 0 ? -max_force : max_force;
        wake_bodies();
        return *this;
    }
    PrismaticJoint &no_motor() {
        enable_motor = false;
        motor_impulse = 0;
        wake_bodies();
        return *this;
    }
    float translation() const {
        if (!a || !b) return 0.0f;
        const Rot ra(a->transform.angle), rb(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, ra);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rb);
        const Vec2 ax = rotate(local_axis_a, ra);
        return (pb - pa).dot(ax);
    }

    void warm_start() override {
        if (!a || !b) return;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float axial = motor_impulse + lower_impulse - upper_impulse;
        const Vec2 P = ax * axial + perp * perp_impulse;
        const float LA = axial * a1 + perp_impulse * s1 + rot_impulse;
        const float LB = axial * a2 + perp_impulse * s2 + rot_impulse;
        apply_impulses(P, LA, LB);
    }

    void solve(float dt) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float axial_k = ma + mb + ia * a1 * a1 + ib * a2 * a2;
        const float axial_mass = axial_k > 1e-12f ? 1.0f / axial_k : 0.0f;

        // 1. Linear motor along axis
        if (enable_motor && max_motor_force > 0.0f && axial_mass > 0.0f) {
            const float cdot = ax.dot(b->velocity - a->velocity) + a2 * b->angular_velocity -
                               a1 * a->angular_velocity;
            float imp = axial_mass * (motor_speed - cdot);
            const float old = motor_impulse;
            const float max_imp = max_motor_force * dt;
            motor_impulse = std::clamp(old + imp, -max_imp, max_imp);
            imp = motor_impulse - old;
            apply_impulses(ax * imp, imp * a1, imp * a2);
        } else {
            motor_impulse = 0.0f;
        }

        // 2. Translation limits along axis
        if (enable_limit && axial_mass > 0.0f) {
            const float cur_t = d.dot(ax);
            if (cur_t <= lower_translation) {
                const float cdot = ax.dot(b->velocity - a->velocity) + a2 * b->angular_velocity -
                                   a1 * a->angular_velocity;
                const float bias = dt > 0.0f ? 0.2f * (cur_t - lower_translation) / dt : 0.0f;
                float imp = -axial_mass * (cdot + bias);
                const float old = lower_impulse;
                lower_impulse = std::max(old + imp, 0.0f);
                imp = lower_impulse - old;
                apply_impulses(ax * imp, imp * a1, imp * a2);
            } else {
                lower_impulse = 0.0f;
            }
            if (cur_t >= upper_translation) {
                const float cdot = ax.dot(a->velocity - b->velocity) + a1 * a->angular_velocity -
                                   a2 * b->angular_velocity;
                const float bias = dt > 0.0f ? 0.2f * (upper_translation - cur_t) / dt : 0.0f;
                float imp = -axial_mass * (cdot + bias);
                const float old = upper_impulse;
                upper_impulse = std::max(old + imp, 0.0f);
                imp = upper_impulse - old;
                apply_impulses(ax * (-imp), -imp * a1, -imp * a2);
            } else {
                upper_impulse = 0.0f;
            }
        } else {
            lower_impulse = upper_impulse = 0.0f;
        }

        // 3. Coupled 2x2 perpendicular translation + angular lock
        const float k11 = ma + mb + ia * s1 * s1 + ib * s2 * s2;
        const float k12 = ia * s1 + ib * s2;
        const float k22 = ia + ib;
        const float cdot1 = perp.dot(b->velocity - a->velocity) + s2 * b->angular_velocity -
                            s1 * a->angular_velocity;
        const float cdot2 = b->angular_velocity - a->angular_velocity;
        const float det = k11 * k22 - k12 * k12;
        if (det > 1e-12f) {
            const float inv = 1.0f / det;
            const float df1 = -(k22 * cdot1 - k12 * cdot2) * inv;
            const float df2 = -(-k12 * cdot1 + k11 * cdot2) * inv;
            perp_impulse += df1;
            rot_impulse += df2;
            apply_impulses(perp * df1, df1 * s1 + df2, df1 * s2 + df2);
        } else if (k11 > 1e-12f) {
            const float df1 = -cdot1 / k11;
            perp_impulse += df1;
            apply_impulses(perp * df1, df1 * s1, df1 * s2);
        }
    }

    void solve_position(float) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);

        // Perpendicular + angular position correction
        const float c1 = std::clamp(perp.dot(d), -max_position_correction, max_position_correction);
        const float c2 = std::clamp(b->transform.angle - a->transform.angle - reference_angle,
                                    -0.2f, 0.2f);
        const float k11 = ma + mb + ia * s1 * s1 + ib * s2 * s2;
        const float k12 = ia * s1 + ib * s2;
        const float k22 = ia + ib;
        const float det = k11 * k22 - k12 * k12;
        if (det > 1e-12f) {
            const float inv = 1.0f / det;
            const float p1 = -(k22 * c1 - k12 * c2) * inv;
            const float p2 = -(-k12 * c1 + k11 * c2) * inv;
            apply_position(perp * p1, p1 * s1 + p2, p1 * s2 + p2);
        } else if (k11 > 1e-12f) {
            const float p1 = -c1 / k11;
            apply_position(perp * p1, p1 * s1, p1 * s2);
        }

        // Limit position correction
        if (enable_limit) {
            const float cur_t = d.dot(ax);
            float lim_err = 0.0f;
            if (cur_t < lower_translation)
                lim_err = std::clamp(cur_t - lower_translation, -max_position_correction, 0.0f);
            else if (cur_t > upper_translation)
                lim_err = std::clamp(cur_t - upper_translation, 0.0f, max_position_correction);
            if (lim_err != 0.0f) {
                const float ak = ma + mb + ia * a1 * a1 + ib * a2 * a2;
                if (ak > 1e-12f) {
                    const float imp = -lim_err / ak;
                    apply_position(ax * imp, imp * a1, imp * a2);
                }
            }
        }
    }

  private:
    void wake_bodies() {
        if (a && a->type == BodyType::Dynamic) a->wake();
        if (b && b->type == BodyType::Dynamic) b->wake();
    }
    static float mass_inv(const Body &body) { return body.is_dynamic() ? body.inverse_mass : 0; }
    static float inertia_inv(const Body &body) {
        return body.is_dynamic() && !body.fixed_rotation ? body.inverse_inertia : 0;
    }
    void apply_impulses(Vec2 P, float LA, float LB) {
        if (a->is_dynamic()) {
            a->velocity -= P * a->inverse_mass;
            if (!a->fixed_rotation) a->angular_velocity -= LA * a->inverse_inertia;
        }
        if (b->is_dynamic()) {
            b->velocity += P * b->inverse_mass;
            if (!b->fixed_rotation) b->angular_velocity += LB * b->inverse_inertia;
        }
    }
    void apply_position(Vec2 P, float LA, float LB) {
        if (a->is_dynamic()) {
            a->transform.position -= P * a->inverse_mass;
            if (!a->fixed_rotation) a->rotate_by(-LA * a->inverse_inertia);
        }
        if (b->is_dynamic()) {
            b->transform.position += P * b->inverse_mass;
            if (!b->fixed_rotation) b->rotate_by(LB * b->inverse_inertia);
        }
    }
};

// Weld joint: locks both 2D anchor coincidence and relative rotation between A
// and B. Supports optional angular spring/damper softness (`stiffness_hz > 0`).
struct WeldJoint : DistanceJoint {
    WeldJoint() { kind = JointKind::Weld; }
    float reference_angle{0};
    float stiffness_hz{0};
    float damping_ratio{0.7f};
    float max_position_correction{0.2f};
    Vec2 linear_impulse{};
    float angular_impulse{0};
    std::uint8_t save_solver_state(float out[8]) const noexcept override {
        out[0] = linear_impulse.x;
        out[1] = linear_impulse.y;
        out[2] = angular_impulse;
        return 3;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 3) {
            linear_impulse.x = in[0];
            linear_impulse.y = in[1];
            angular_impulse = in[2];
        }
    }

    WeldJoint &softness(float hz, float damping = 0.7f) {
        stiffness_hz = std::max(0.0f, hz);
        damping_ratio = std::max(0.0f, damping);
        if (a && a->type == BodyType::Dynamic) a->wake();
        if (b && b->type == BodyType::Dynamic) b->wake();
        return *this;
    }

    void warm_start() override {
        if (!a || !b) return;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 mid = (pa + pb) * 0.5f;
        const Vec2 ra = mid - a->center_of_mass(rot_a);
        const Vec2 rb = mid - b->center_of_mass(rot_b);
        if (a->is_dynamic()) {
            a->velocity -= linear_impulse * a->inverse_mass;
            if (!a->fixed_rotation)
                a->angular_velocity -= (ra.cross(linear_impulse) + angular_impulse) * a->inverse_inertia;
        }
        if (b->is_dynamic()) {
            b->velocity += linear_impulse * b->inverse_mass;
            if (!b->fixed_rotation)
                b->angular_velocity += (rb.cross(linear_impulse) + angular_impulse) * b->inverse_inertia;
        }
    }

    void solve(float dt) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 mid = (pa + pb) * 0.5f;
        const Vec2 ra = mid - a->center_of_mass(rot_a);
        const Vec2 rb = mid - b->center_of_mass(rot_b);

        // 1. Angular lock (rigid or soft spring/damper)
        const float inv_i = ia + ib;
        if (inv_i > 1e-12f) {
            const float cdot_w = b->angular_velocity - a->angular_velocity;
            float dw = 0.0f;
            if (stiffness_hz > 0.0f && dt > 0.0f) {
                const float eff_i = 1.0f / inv_i;
                const float omega = 2.0f * 3.14159265358979323846f * stiffness_hz;
                const float d_coeff = 2.0f * eff_i * damping_ratio * omega;
                const float k_coeff = eff_i * omega * omega;
                const float h_k = dt * k_coeff;
                const float gamma = 1.0f / (dt * (d_coeff + h_k));
                const float ang_err = b->transform.angle - a->transform.angle - reference_angle;
                const float bias = ang_err * h_k * gamma;
                dw = -(cdot_w + bias + angular_impulse * gamma) / (inv_i + gamma);
            } else {
                dw = -cdot_w / inv_i;
            }
            angular_impulse += dw;
            if (a->is_dynamic() && !a->fixed_rotation) a->angular_velocity -= dw * ia;
            if (b->is_dynamic() && !b->fixed_rotation) b->angular_velocity += dw * ib;
        }

        // 2. 2x2 point-to-point linear lock
        const float k11 = ma + mb + ia * ra.y * ra.y + ib * rb.y * rb.y;
        const float k12 = -ia * ra.x * ra.y - ib * rb.x * rb.y;
        const float k22 = ma + mb + ia * ra.x * ra.x + ib * rb.x * rb.x;
        const float det = k11 * k22 - k12 * k12;
        if (det > 1e-12f) {
            const Vec2 va = a->velocity + Vec2{-a->angular_velocity * ra.y, a->angular_velocity * ra.x};
            const Vec2 vb = b->velocity + Vec2{-b->angular_velocity * rb.y, b->angular_velocity * rb.x};
            const Vec2 cdot = vb - va;
            const float inv = 1.0f / det;
            const Vec2 dp{-(k22 * cdot.x - k12 * cdot.y) * inv,
                          -(-k12 * cdot.x + k11 * cdot.y) * inv};
            linear_impulse += dp;
            if (a->is_dynamic()) {
                a->velocity -= dp * ma;
                if (!a->fixed_rotation) a->angular_velocity -= ra.cross(dp) * ia;
            }
            if (b->is_dynamic()) {
                b->velocity += dp * mb;
                if (!b->fixed_rotation) b->angular_velocity += rb.cross(dp) * ib;
            }
        }
    }

    void solve_position(float) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        Vec2 err = pb - pa;
        const float err_len = err.length();
        if (err_len > max_position_correction && err_len > 1e-6f)
            err = err * (max_position_correction / err_len);

        const float k11 = ma + mb + ia * ra.y * ra.y + ib * rb.y * rb.y;
        const float k12 = -ia * ra.x * ra.y - ib * rb.x * rb.y;
        const float k22 = ma + mb + ia * ra.x * ra.x + ib * rb.x * rb.x;
        const float det = k11 * k22 - k12 * k12;
        if (det > 1e-12f) {
            const float inv = 1.0f / det;
            const Vec2 dp{-(k22 * err.x - k12 * err.y) * inv,
                          -(-k12 * err.x + k11 * err.y) * inv};
            if (a->is_dynamic()) {
                a->transform.position -= dp * ma;
                if (!a->fixed_rotation) a->rotate_by(-ra.cross(dp) * ia);
            }
            if (b->is_dynamic()) {
                b->transform.position += dp * mb;
                if (!b->fixed_rotation) b->rotate_by(rb.cross(dp) * ib);
            }
        }

        if (stiffness_hz <= 0.0f && (ia + ib) > 1e-12f) {
            const float ang_err = std::clamp(
                b->transform.angle - a->transform.angle - reference_angle, -0.2f, 0.2f);
            const float dw = -ang_err / (ia + ib);
            if (a->is_dynamic() && !a->fixed_rotation) a->rotate_by(-dw * ia);
            if (b->is_dynamic() && !b->fixed_rotation) b->rotate_by(dw * ib);
        }
    }

  private:
    static float mass_inv(const Body &body) { return body.is_dynamic() ? body.inverse_mass : 0; }
    static float inertia_inv(const Body &body) {
        return body.is_dynamic() && !body.fixed_rotation ? body.inverse_inertia : 0;
    }
};

// Wheel (suspension) joint: locks perpendicular translation along `local_axis_a`,
// provides spring/damper suspension along `local_axis_a`, optional travel limits,
// and an optional rotational wheel motor.
struct WheelJoint : DistanceJoint {
    WheelJoint() { kind = JointKind::Wheel; }
    Vec2 local_axis_a{0, 1};
    float stiffness_hz{4.0f};
    float damping_ratio{0.7f};
    bool enable_limit{false};
    float lower_translation{0}, upper_translation{0};
    bool enable_motor{false};
    float motor_speed{0}, max_motor_torque{0};
    float max_position_correction{0.2f};
    float perp_impulse{0}, spring_impulse{0}, motor_impulse{0};
    float lower_impulse{0}, upper_impulse{0};
    std::uint8_t save_solver_state(float out[8]) const noexcept override {
        out[0] = perp_impulse;
        out[1] = spring_impulse;
        out[2] = motor_impulse;
        out[3] = lower_impulse;
        out[4] = upper_impulse;
        return 5;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 5) {
            perp_impulse = in[0];
            spring_impulse = in[1];
            motor_impulse = in[2];
            lower_impulse = in[3];
            upper_impulse = in[4];
        }
    }

    WheelJoint &axis(Vec2 local_axis) {
        const float len = local_axis.length();
        local_axis_a = len > 1e-6f ? local_axis / len : Vec2{0, 1};
        wake_bodies();
        return *this;
    }
    WheelJoint &suspension(float hz, float damping = 0.7f) {
        stiffness_hz = std::max(0.0f, hz);
        damping_ratio = std::max(0.0f, damping);
        wake_bodies();
        return *this;
    }
    WheelJoint &motor(float speed, float max_torque) {
        enable_motor = true;
        motor_speed = speed;
        max_motor_torque = max_torque < 0 ? -max_torque : max_torque;
        wake_bodies();
        return *this;
    }
    WheelJoint &no_motor() {
        enable_motor = false;
        motor_impulse = 0;
        wake_bodies();
        return *this;
    }
    WheelJoint &limit(float lower, float upper) {
        enable_limit = true;
        lower_translation = lower < upper ? lower : upper;
        upper_translation = lower < upper ? upper : lower;
        wake_bodies();
        return *this;
    }
    WheelJoint &no_limit() {
        enable_limit = false;
        lower_impulse = upper_impulse = 0;
        wake_bodies();
        return *this;
    }
    float translation() const {
        if (!a || !b) return 0.0f;
        const Rot ra(a->transform.angle), rb(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, ra);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rb);
        return (pb - pa).dot(rotate(local_axis_a, ra));
    }

    void warm_start() override {
        if (!a || !b) return;
        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float axial = spring_impulse + lower_impulse - upper_impulse;
        const Vec2 P = ax * axial + perp * perp_impulse;
        const float LA = axial * a1 + perp_impulse * s1 + motor_impulse;
        const float LB = axial * a2 + perp_impulse * s2 + motor_impulse;
        apply_impulses(P, LA, LB);
    }

    void solve(float dt) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float axial_k = ma + mb + ia * a1 * a1 + ib * a2 * a2;
        const float axial_mass = axial_k > 1e-12f ? 1.0f / axial_k : 0.0f;

        // 1. Suspension spring/damper along axis
        if (stiffness_hz > 0.0f && axial_mass > 0.0f && dt > 0.0f) {
            const float omega = 2.0f * 3.14159265358979323846f * stiffness_hz;
            const float d_coeff = 2.0f * axial_mass * damping_ratio * omega;
            const float k_coeff = axial_mass * omega * omega;
            const float h_k = dt * k_coeff;
            const float gamma = 1.0f / (dt * (d_coeff + h_k));
            const float cur_t = d.dot(ax);
            const float bias = cur_t * h_k * gamma;
            const float cdot = ax.dot(b->velocity - a->velocity) + a2 * b->angular_velocity -
                               a1 * a->angular_velocity;
            const float imp = -(cdot + bias + spring_impulse * gamma) / (axial_k + gamma);
            spring_impulse += imp;
            apply_impulses(ax * imp, imp * a1, imp * a2);
        } else {
            spring_impulse = 0.0f;
        }

        // 2. Rotational motor
        if (enable_motor && max_motor_torque > 0.0f && (ia + ib) > 1e-12f) {
            const float cdot = b->angular_velocity - a->angular_velocity - motor_speed;
            float imp = -cdot / (ia + ib);
            const float old = motor_impulse;
            const float max_imp = max_motor_torque * dt;
            motor_impulse = std::clamp(old + imp, -max_imp, max_imp);
            imp = motor_impulse - old;
            if (a->is_dynamic() && !a->fixed_rotation) a->angular_velocity -= imp * ia;
            if (b->is_dynamic() && !b->fixed_rotation) b->angular_velocity += imp * ib;
        } else {
            motor_impulse = 0.0f;
        }

        // 3. Suspension travel limits
        if (enable_limit && axial_mass > 0.0f) {
            const float cur_t = d.dot(ax);
            if (cur_t <= lower_translation) {
                const float cdot = ax.dot(b->velocity - a->velocity) + a2 * b->angular_velocity -
                                   a1 * a->angular_velocity;
                const float bias = dt > 0.0f ? 0.2f * (cur_t - lower_translation) / dt : 0.0f;
                float imp = -axial_mass * (cdot + bias);
                const float old = lower_impulse;
                lower_impulse = std::max(old + imp, 0.0f);
                imp = lower_impulse - old;
                apply_impulses(ax * imp, imp * a1, imp * a2);
            } else {
                lower_impulse = 0.0f;
            }
            if (cur_t >= upper_translation) {
                const float cdot = ax.dot(a->velocity - b->velocity) + a1 * a->angular_velocity -
                                   a2 * b->angular_velocity;
                const float bias = dt > 0.0f ? 0.2f * (upper_translation - cur_t) / dt : 0.0f;
                float imp = -axial_mass * (cdot + bias);
                const float old = upper_impulse;
                upper_impulse = std::max(old + imp, 0.0f);
                imp = upper_impulse - old;
                apply_impulses(ax * (-imp), -imp * a1, -imp * a2);
            } else {
                upper_impulse = 0.0f;
            }
        } else {
            lower_impulse = upper_impulse = 0.0f;
        }

        // 4. Rigid perpendicular guide constraint
        const float pk = ma + mb + ia * s1 * s1 + ib * s2 * s2;
        if (pk > 1e-12f) {
            const float cdot = perp.dot(b->velocity - a->velocity) + s2 * b->angular_velocity -
                               s1 * a->angular_velocity;
            const float imp = -cdot / pk;
            perp_impulse += imp;
            apply_impulses(perp * imp, imp * s1, imp * s2);
        }
    }

    void solve_position(float) override {
        if (!a || !b) return;
        const float ma = mass_inv(*a), mb = mass_inv(*b);
        const float ia = inertia_inv(*a), ib = inertia_inv(*b);
        if (ma + mb + ia + ib <= 0.0f) return;

        const Rot rot_a(a->transform.angle), rot_b(b->transform.angle);
        const Vec2 pa = a->transform.position + rotate(anchor_a, rot_a);
        const Vec2 pb = b->transform.position + rotate(anchor_b, rot_b);
        const Vec2 ra = pa - a->center_of_mass(rot_a);
        const Vec2 rb = pb - b->center_of_mass(rot_b);
        const Vec2 d = pb - pa;
        const Vec2 ax = rotate(local_axis_a, rot_a);
        const Vec2 perp{-ax.y, ax.x};
        const float s1 = (d + ra).cross(perp), s2 = rb.cross(perp);
        const float a1 = (d + ra).cross(ax), a2 = rb.cross(ax);

        const float c_perp = std::clamp(perp.dot(d), -max_position_correction, max_position_correction);
        const float pk = ma + mb + ia * s1 * s1 + ib * s2 * s2;
        if (pk > 1e-12f) {
            const float imp = -c_perp / pk;
            apply_position(perp * imp, imp * s1, imp * s2);
        }

        if (enable_limit) {
            const float cur_t = d.dot(ax);
            float lim_err = 0.0f;
            if (cur_t < lower_translation)
                lim_err = std::clamp(cur_t - lower_translation, -max_position_correction, 0.0f);
            else if (cur_t > upper_translation)
                lim_err = std::clamp(cur_t - upper_translation, 0.0f, max_position_correction);
            if (lim_err != 0.0f) {
                const float ak = ma + mb + ia * a1 * a1 + ib * a2 * a2;
                if (ak > 1e-12f) {
                    const float imp = -lim_err / ak;
                    apply_position(ax * imp, imp * a1, imp * a2);
                }
            }
        }
    }

  private:
    void wake_bodies() {
        if (a && a->type == BodyType::Dynamic) a->wake();
        if (b && b->type == BodyType::Dynamic) b->wake();
    }
    static float mass_inv(const Body &body) { return body.is_dynamic() ? body.inverse_mass : 0; }
    static float inertia_inv(const Body &body) {
        return body.is_dynamic() && !body.fixed_rotation ? body.inverse_inertia : 0;
    }
    void apply_impulses(Vec2 P, float LA, float LB) {
        if (a->is_dynamic()) {
            a->velocity -= P * a->inverse_mass;
            if (!a->fixed_rotation) a->angular_velocity -= LA * a->inverse_inertia;
        }
        if (b->is_dynamic()) {
            b->velocity += P * b->inverse_mass;
            if (!b->fixed_rotation) b->angular_velocity += LB * b->inverse_inertia;
        }
    }
    void apply_position(Vec2 P, float LA, float LB) {
        if (a->is_dynamic()) {
            a->transform.position -= P * a->inverse_mass;
            if (!a->fixed_rotation) a->rotate_by(-LA * a->inverse_inertia);
        }
        if (b->is_dynamic()) {
            b->transform.position += P * b->inverse_mass;
            if (!b->fixed_rotation) b->rotate_by(LB * b->inverse_inertia);
        }
    }
};

} // namespace butter::physics2d
