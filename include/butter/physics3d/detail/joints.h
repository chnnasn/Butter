#pragma once

#include "butter/physics3d/detail/body.h"
#include "butter/physics3d/softness.h"
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace butter::physics3d {

enum class JointKind : std::uint8_t {
    Distance,
    Spring,
    Hinge,
    Prismatic,
    Weld,
    Wheel,
    BallSocket,
};

namespace joint_detail {

inline Mat3 skew(const Vec3 &r) {
    return Mat3{
        0.0f, -r.z, r.y,
        r.z, 0.0f, -r.x,
        -r.y, r.x, 0.0f,
    };
}

// 3x3 effective mass matrix K = M_a^-1 + M_b^-1 - [ra]x * Ia^-1 * [ra]x - [rb]x * Ib^-1 * [rb]x
inline Mat3 point_to_point_k(const Body &a, const Mat3 &inv_ia, const Vec3 &ra,
                             const Body &b, const Mat3 &inv_ib, const Vec3 &rb) {
    const Mat3 sa = skew(ra);
    const Mat3 sb = skew(rb);
    const Mat3 ka = sa * inv_ia * sa.transposed();
    const Mat3 kb = sb * inv_ib * sb.transposed();
    const float ma = a.type == BodyType::Dynamic ? a.inverse_mass : 0;
    const float mb = b.type == BodyType::Dynamic ? b.inverse_mass : 0;
    const Vec3 diagonal = a.project_linear({ma, ma, ma}) + b.project_linear({mb, mb, mb});
    Mat3 k = Mat3::diagonal(diagonal.x, diagonal.y, diagonal.z);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            k.m[i][j] += ka.m[i][j] + kb.m[i][j];
    // A fully immovable row would make the inverse vanish for the free
    // axes too. Its impulse has no translational or angular response.
    if (a.linear_lock_mask || b.linear_lock_mask)
        for (int i = 0; i < 3; ++i)
            if (k.m[i][i] == 0) k.m[i][i] = 1;
    return k;
}

inline float linear_k(const Body &a, const Body &b, const Vec3 &axis) {
    return (a.type == BodyType::Dynamic ? a.directional_mass(axis, a.inverse_mass) : 0) +
           (b.type == BodyType::Dynamic ? b.directional_mass(axis, b.inverse_mass) : 0);
}

inline void apply_linear_angular_impulse(Body &a, Body &b,
                                         const Vec3 &ra, const Vec3 &rb,
                                         const Mat3 &inv_ia, const Mat3 &inv_ib,
                                         const Vec3 &impulse) {
    if (a.type == BodyType::Dynamic && a.inverse_mass > 0.0f) {
        a.velocity -= a.project_linear(impulse) * a.inverse_mass;
        a.angular_velocity -= inv_ia * ra.cross(impulse);
    }
    if (b.type == BodyType::Dynamic && b.inverse_mass > 0.0f) {
        b.velocity += b.project_linear(impulse) * b.inverse_mass;
        b.angular_velocity += inv_ib * rb.cross(impulse);
    }
}

inline void apply_angular_impulse(Body &a, Body &b,
                                  const Mat3 &inv_ia, const Mat3 &inv_ib,
                                  const Vec3 &ang_impulse) {
    if (a.type == BodyType::Dynamic && a.inverse_mass > 0.0f)
        a.angular_velocity -= inv_ia * ang_impulse;
    if (b.type == BodyType::Dynamic && b.inverse_mass > 0.0f)
        b.angular_velocity += inv_ib * ang_impulse;
}

inline Vec3 angular_error_world(const Quat &qa, const Quat &qb, const Quat &ref_rot) {
    // Target qb = qa * ref_rot; error rotation q_err = qb * (qa * ref_rot)^-1.
    const Quat target = (qa * ref_rot).normalized();
    Quat q_err = (qb * target.conjugate()).normalized();
    if (q_err.w < 0.0f)
        q_err = {-q_err.w, -q_err.x, -q_err.y, -q_err.z};
    return Vec3{q_err.x, q_err.y, q_err.z} * 2.0f;
}

inline float twist_angle_around_axis(const Quat &qa, const Quat &qb, const Quat &ref_rot,
                                     const Vec3 &world_axis) {
    const Quat target = (qa * ref_rot).normalized();
    Quat q_err = (qb * target.conjugate()).normalized();
    if (q_err.w < 0.0f)
        q_err = {-q_err.w, -q_err.x, -q_err.y, -q_err.z};
    const Vec3 v{q_err.x, q_err.y, q_err.z};
    const float proj = v.dot(world_axis);
    return 2.0f * std::atan2(proj, q_err.w);
}

inline void apply_position_impulse(Body &a, Body &b,
                                   const Vec3 &ra, const Vec3 &rb,
                                   const Mat3 &inv_ia, const Mat3 &inv_ib,
                                   const Vec3 &impulse) {
    if (a.type == BodyType::Dynamic && a.inverse_mass > 0.0f) {
        a.transform.position -= a.project_linear(impulse) * a.inverse_mass;
        const Vec3 dw = inv_ia * ra.cross(impulse);
        const float mag = dw.length();
        if (mag > 1.0e-7f)
            a.rotate_by(Quat::from_axis_angle(dw / mag, -mag));
    }
    if (b.type == BodyType::Dynamic && b.inverse_mass > 0.0f) {
        b.transform.position += b.project_linear(impulse) * b.inverse_mass;
        const Vec3 dw = inv_ib * rb.cross(impulse);
        const float mag = dw.length();
        if (mag > 1.0e-7f)
            b.rotate_by(Quat::from_axis_angle(dw / mag, mag));
    }
}

} // namespace joint_detail

// ---------------------------------------------------------------------------
// 1. DistanceJoint (and base for all 3D joints, matching physics2d hierarchy)
// ---------------------------------------------------------------------------
struct DistanceJoint {
    Body *a{nullptr};
    Body *b{nullptr};
    Vec3 anchor_a{}; // local to body A origin
    Vec3 anchor_b{}; // local to body B origin
    float length{1.0f};
    float min_length{-1.0f}; // >= 0 enables range mode
    float max_length{-1.0f};
    float spring_stiffness{0.0f}; // > 0 for spring mode
    float hertz{0.0f};
    float damping_ratio{0.7f};
    bool collide_connected{true};
    bool enabled{true};
    std::uint64_t user_data{};
    // Breakable joint state & thresholds (0 = unbreakable).
    float break_force{0.0f};
    float break_torque{0.0f};
    float damage{0.0f};
    float max_damage{0.0f};
    bool broken{false};
    float last_torque_impulse{0.0f};

    DistanceJoint &set_break_force(float f) noexcept { break_force = std::max(0.0f, f); return *this; }
    DistanceJoint &set_break_torque(float t) noexcept { break_torque = std::max(0.0f, t); return *this; }
    DistanceJoint &set_max_damage(float d) noexcept { max_damage = std::max(0.0f, d); return *this; }
    virtual float reaction_force(float dt) const noexcept {
        return dt > 0.0f ? std::abs(accumulated_impulse) / dt : 0.0f;
    }
    virtual float reaction_torque(float dt) const noexcept {
        return dt > 0.0f ? std::abs(last_torque_impulse) / dt : 0.0f;
    }
    virtual std::uint8_t save_solver_state(float out[12]) const noexcept {
        out[0] = accumulated_impulse;
        out[1] = last_torque_impulse;
        return 2;
    }
    virtual void load_solver_state(const float *in, std::uint8_t count) noexcept {
        if (count >= 2) {
            accumulated_impulse = in[0];
            last_torque_impulse = in[1];
        }
    }

    // Cached solver state
    float accumulated_impulse{0.0f};
    Vec3 cached_ra{};
    Vec3 cached_rb{};
    Vec3 cached_axis{};
    Mat3 cached_inv_ia{Mat3::zero()};
    Mat3 cached_inv_ib{Mat3::zero()};
    float cached_mass{0.0f};
    float cached_bias{0.0f};
    float cached_gamma{0.0f};

    virtual ~DistanceJoint() = default;
    virtual void clear_inactive_impulses() {
        if (!enabled) accumulated_impulse = 0;
    }
    virtual JointKind kind() const { return JointKind::Distance; }

    virtual void prepare_velocity(float dt) {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        cached_ra = wa - a->center_of_mass();
        cached_rb = wb - b->center_of_mass();
        const Vec3 delta = wb - wa;
        const float dist = delta.length();
        cached_axis = dist > 1.0e-6f ? (delta / dist) : Vec3::up();

        const Vec3 ran = cached_ra.cross(cached_axis);
        const Vec3 rbn = cached_rb.cross(cached_axis);
        const float inv_m = joint_detail::linear_k(*a, *b, cached_axis);
        float k = inv_m + ran.dot(cached_inv_ia * ran) + rbn.dot(cached_inv_ib * rbn);

        float target = length;
        if (min_length >= 0.0f && dist < min_length) target = min_length;
        else if (max_length >= 0.0f && dist > max_length) target = max_length;
        else if (min_length >= 0.0f && max_length >= 0.0f) {
            cached_mass = 0.0f;
            accumulated_impulse = 0.0f;
            return;
        }

        const float eff_hertz = hertz > 0.0f ? hertz : (spring_stiffness > 0.0f ? std::sqrt(spring_stiffness) : 0.0f);
        cached_gamma = 0.0f;
        cached_bias = 0.0f;
        const float C = dist - target;
        if (eff_hertz > 0.0f && k > 0.0f) {
            const float m_eff = 1.0f / k;
            const float omega = kTwoPi * eff_hertz;
            const float d = 2.0f * m_eff * damping_ratio * omega;
            const float stiff = m_eff * omega * omega;
            const float h = dt;
            cached_gamma = h * (d + h * stiff);
            cached_gamma = cached_gamma > 0.0f ? 1.0f / cached_gamma : 0.0f;
            cached_bias = C * h * stiff * cached_gamma;
            k += cached_gamma;
        } else {
            cached_bias = 0.2f * C / dt;
        }
        cached_mass = k > 1.0e-12f ? 1.0f / k : 0.0f;

        if (cached_mass > 0.0f && accumulated_impulse != 0.0f) {
            joint_detail::apply_linear_angular_impulse(
                *a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib,
                cached_axis * accumulated_impulse);
        }
    }

    virtual void solve_velocity(float /*dt*/) {
        if (!enabled || !a || !b || cached_mass <= 0.0f)
            return;
        const Vec3 va = a->velocity + a->angular_velocity.cross(cached_ra);
        const Vec3 vb = b->velocity + b->angular_velocity.cross(cached_rb);
        const float cdot = cached_axis.dot(vb - va);
        const float impulse = -cached_mass * (cdot + cached_bias + cached_gamma * accumulated_impulse);
        accumulated_impulse += impulse;
        joint_detail::apply_linear_angular_impulse(
            *a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib,
            cached_axis * impulse);
    }

    virtual float solve_position() {
        if (!enabled || !a || !b || hertz > 0.0f || spring_stiffness > 0.0f)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 delta = wb - wa;
        const float dist = delta.length();
        float target = length;
        if (min_length >= 0.0f && max_length >= 0.0f) {
            if (dist >= min_length && dist <= max_length)
                return 0.0f;
            target = std::clamp(dist, min_length, max_length);
        }
        const float C = dist - target;
        if (std::abs(C) <= 1.0e-4f || dist <= 1.0e-6f)
            return 0.0f;
        const Vec3 axis = delta / dist;
        const Vec3 ra = wa - a->center_of_mass();
        const Vec3 rb = wb - b->center_of_mass();
        const Mat3 inv_ia = a->world_inverse_inertia_tensor();
        const Mat3 inv_ib = b->world_inverse_inertia_tensor();
        const Vec3 ran = ra.cross(axis);
        const Vec3 rbn = rb.cross(axis);
        const float inv_m = joint_detail::linear_k(*a, *b, axis);
        const float k = inv_m + ran.dot(inv_ia * ran) + rbn.dot(inv_ib * rbn);
        if (k <= 1.0e-12f)
            return 0.0f;
        const float lambda = -std::clamp(C, -0.2f, 0.2f) / k;
        joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, axis * lambda);
        return std::abs(C);
    }
};

// ---------------------------------------------------------------------------
// 2. SpringJoint
// ---------------------------------------------------------------------------
struct SpringJoint : DistanceJoint {
    JointKind kind() const override { return JointKind::Spring; }
};

// ---------------------------------------------------------------------------
// 3. BallSocketJoint (3-DOF point-to-point spherical joint)
// ---------------------------------------------------------------------------
struct BallSocketJoint : DistanceJoint {
    Vec3 p2p_impulse{};
    Mat3 p2p_mass{Mat3::zero()};

    // Angles are radians relative to the pose at joint creation.
    Vec3 local_twist_axis{1, 0, 0};
    Quat reference_rotation{};
    float max_swing{kPi}, min_twist{-kPi}, max_twist{kPi};
    float angular_damping{0.0f}; // inverse seconds

    Vec3 swing_axis{}, twist_axis{};
    float swing_error{}, twist_error{};

    JointKind kind() const override { return JointKind::BallSocket; }
    std::uint8_t save_solver_state(float out[12]) const noexcept override {
        out[0] = p2p_impulse.x;
        out[1] = p2p_impulse.y;
        out[2] = p2p_impulse.z;
        return 3;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 3)
            p2p_impulse = {in[0], in[1], in[2]};
    }

    void prepare_velocity(float dt) override {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        cached_ra = transform_point(a->transform, anchor_a) - a->center_of_mass();
        cached_rb = transform_point(b->transform, anchor_b) - b->center_of_mass();
        const Mat3 K = joint_detail::point_to_point_k(*a, cached_inv_ia, cached_ra, *b, cached_inv_ib, cached_rb);
        p2p_mass = mat3_inverse(K);
        swing_error = twist_error = 0.0f;
        if (max_swing < kPi || min_twist > -kPi || max_twist < kPi) {
            const Vec3 local = local_twist_axis.length_squared() > 1.0e-12f
                                   ? local_twist_axis.normalized() : Vec3{1, 0, 0};
            const Vec3 axis_a = quat_rotate(a->transform.rotation, local);
            twist_axis = quat_rotate(b->transform.rotation, quat_inv_rotate(reference_rotation, local));
            const float cosine = std::clamp(axis_a.dot(twist_axis), -1.0f, 1.0f);
            const float swing = std::acos(cosine);
            swing_error = std::max(0.0f, swing - std::clamp(max_swing, 0.0f, kPi));
            swing_axis = axis_a.cross(twist_axis);
            if (swing_axis.length_squared() > 1.0e-12f)
                swing_axis = swing_axis.normalized();
            else {
                Vec3 tangent;
                build_tangent_basis(axis_a, swing_axis, tangent);
            }
            const float twist = joint_detail::twist_angle_around_axis(a->transform.rotation,
                                     b->transform.rotation, reference_rotation, axis_a);
            twist_error = twist - std::clamp(twist, std::min(min_twist, max_twist), std::max(min_twist, max_twist));
        }
        if (angular_damping > 0.0f) {
            const Vec3 dw = b->angular_velocity - a->angular_velocity;
            const Vec3 impulse = mat3_inverse(mat3_add(cached_inv_ia, cached_inv_ib)) * dw *
                                 std::expm1(-angular_damping * dt);
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, impulse);
        }
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, p2p_impulse);
    }

    void solve_velocity(float dt) override {
        if (!enabled || !a || !b)
            return;
        const Vec3 va = a->velocity + a->angular_velocity.cross(cached_ra);
        const Vec3 vb = b->velocity + b->angular_velocity.cross(cached_rb);
        const Vec3 impulse = p2p_mass * (va - vb);
        p2p_impulse += impulse;
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, impulse);
        auto solve_limit = [&](Vec3 axis, float error) {
            if (error == 0.0f || dt <= 0.0f) return;
            const float k = axis.dot((cached_inv_ia * axis) + (cached_inv_ib * axis));
            const float outward = axis.dot(b->angular_velocity - a->angular_velocity) + 0.2f * error / dt;
            if (k > 1.0e-12f && outward * error > 0.0f)
                joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, axis * (-outward / k));
        };
        solve_limit(swing_axis, swing_error);
        solve_limit(twist_axis, twist_error);
    }

    float solve_position() override {
        if (!enabled || !a || !b)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 C = wb - wa;
        const float err = C.length();
        if (err <= 1.0e-4f)
            return 0.0f;
        const Vec3 ra = wa - a->center_of_mass();
        const Vec3 rb = wb - b->center_of_mass();
        const Mat3 inv_ia = a->world_inverse_inertia_tensor();
        const Mat3 inv_ib = b->world_inverse_inertia_tensor();
        const Mat3 K = joint_detail::point_to_point_k(*a, inv_ia, ra, *b, inv_ib, rb);
        const Vec3 clamped = err > 0.2f ? (C * (0.2f / err)) : C;
        const Vec3 impulse = mat3_inverse(K) * (-clamped);
        joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, impulse);
        return err;
    }
};

// ---------------------------------------------------------------------------
// 4. HingeJoint (3D revolute: 3 translation + 2 perp rotation + limits + motor)
// ---------------------------------------------------------------------------
struct HingeJoint : DistanceJoint {
    Vec3 local_axis_a{0.0f, 0.0f, 1.0f};
    Vec3 local_axis_b{0.0f, 0.0f, 1.0f};
    Quat reference_rotation{};
    bool enable_limit{false};
    float lower_angle{0.0f};
    float upper_angle{0.0f};
    bool enable_motor{false};
    float motor_speed{0.0f};
    float max_motor_torque{0.0f};

    Vec3 p2p_impulse{};
    Mat3 p2p_mass{Mat3::zero()};
    Vec3 axis_world{0.0f, 0.0f, 1.0f};
    Vec3 perp1{1.0f, 0.0f, 0.0f};
    Vec3 perp2{0.0f, 1.0f, 0.0f};
    float ang_imp1{0.0f};
    float ang_imp2{0.0f};
    float motor_impulse{0.0f};
    float limit_impulse{0.0f};
    float axis_eff_mass{0.0f};
    float perp1_mass{0.0f};
    float perp2_mass{0.0f};
    float current_angle{0.0f};
    float ang_bias1{0.0f};
    float ang_bias2{0.0f};

    JointKind kind() const override { return JointKind::Hinge; }
    std::uint8_t save_solver_state(float out[12]) const noexcept override {
        out[0] = p2p_impulse.x;
        out[1] = p2p_impulse.y;
        out[2] = p2p_impulse.z;
        out[3] = ang_imp1;
        out[4] = ang_imp2;
        out[5] = motor_impulse;
        out[6] = limit_impulse;
        return 7;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 7) {
            p2p_impulse = {in[0], in[1], in[2]};
            ang_imp1 = in[3];
            ang_imp2 = in[4];
            motor_impulse = in[5];
            limit_impulse = in[6];
        }
    }
    void clear_inactive_impulses() override {
        if (!enabled || !enable_motor) motor_impulse = 0;
        if (!enabled || !enable_limit) limit_impulse = 0;
    }

    float angle() const {
        if (!a || !b) return 0.0f;
        const Vec3 wa = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        return joint_detail::twist_angle_around_axis(a->transform.rotation, b->transform.rotation,
                                                     reference_rotation, wa);
    }

    void prepare_velocity(float dt) override {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        cached_ra = transform_point(a->transform, anchor_a) - a->center_of_mass();
        cached_rb = transform_point(b->transform, anchor_b) - b->center_of_mass();
        p2p_mass = mat3_inverse(joint_detail::point_to_point_k(
            *a, cached_inv_ia, cached_ra, *b, cached_inv_ib, cached_rb));

        const Vec3 ax_a = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        const Vec3 ax_b = quat_rotate(b->transform.rotation, local_axis_b).normalized();
        axis_world = ax_a;
        build_tangent_basis(axis_world, perp1, perp2);

        const Mat3 inv_i_sum = mat3_add(cached_inv_ia, cached_inv_ib);
        const float k_axis = axis_world.dot(inv_i_sum * axis_world);
        axis_eff_mass = k_axis > 1.0e-12f ? 1.0f / k_axis : 0.0f;
        const float k_p1 = perp1.dot(inv_i_sum * perp1);
        const float k_p2 = perp2.dot(inv_i_sum * perp2);
        perp1_mass = k_p1 > 1.0e-12f ? 1.0f / k_p1 : 0.0f;
        perp2_mass = k_p2 > 1.0e-12f ? 1.0f / k_p2 : 0.0f;

        const Vec3 align_err = ax_a.cross(ax_b);
        ang_bias1 = 0.2f * align_err.dot(perp1) / dt;
        ang_bias2 = 0.2f * align_err.dot(perp2) / dt;
        current_angle = joint_detail::twist_angle_around_axis(
            a->transform.rotation, b->transform.rotation, reference_rotation, axis_world);

        if (!enable_motor) motor_impulse = 0.0f;
        if (!enable_limit || (current_angle > lower_angle && current_angle < upper_angle))
            limit_impulse = 0.0f;
        else if (current_angle <= lower_angle)
            limit_impulse = std::max(limit_impulse, 0.0f);
        else
            limit_impulse = std::min(limit_impulse, 0.0f);
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, p2p_impulse);
        const Vec3 warm_ang = perp1 * ang_imp1 + perp2 * ang_imp2 +
                              axis_world * ((enable_motor ? motor_impulse : 0.0f) + (enable_limit ? limit_impulse : 0.0f));
        joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, warm_ang);
    }

    void solve_velocity(float dt) override {
        if (!enabled || !a || !b)
            return;
        if (enable_motor && axis_eff_mass > 0.0f) {
            const float cdot = axis_world.dot(b->angular_velocity - a->angular_velocity) - motor_speed;
            float imp = -axis_eff_mass * cdot;
            const float old = motor_impulse;
            const float max_imp = max_motor_torque * dt;
            motor_impulse = std::clamp(old + imp, -max_imp, max_imp);
            imp = motor_impulse - old;
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, axis_world * imp);
        }
        if (enable_limit && axis_eff_mass > 0.0f) {
            if (current_angle <= lower_angle) {
                const float cdot = axis_world.dot(b->angular_velocity - a->angular_velocity);
                float imp = -axis_eff_mass * (cdot + 0.2f * (current_angle - lower_angle) / dt);
                const float old = limit_impulse;
                limit_impulse = std::max(old + imp, 0.0f);
                imp = limit_impulse - old;
                joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, axis_world * imp);
            } else if (current_angle >= upper_angle) {
                const float cdot = axis_world.dot(b->angular_velocity - a->angular_velocity);
                float imp = -axis_eff_mass * (cdot + 0.2f * (current_angle - upper_angle) / dt);
                const float old = limit_impulse;
                limit_impulse = std::min(old + imp, 0.0f);
                imp = limit_impulse - old;
                joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, axis_world * imp);
            } else {
                limit_impulse = 0.0f;
            }
        }
        if (perp1_mass > 0.0f) {
            const float cdot = perp1.dot(b->angular_velocity - a->angular_velocity) + ang_bias1;
            const float imp = -perp1_mass * cdot;
            ang_imp1 += imp;
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, perp1 * imp);
        }
        if (perp2_mass > 0.0f) {
            const float cdot = perp2.dot(b->angular_velocity - a->angular_velocity) + ang_bias2;
            const float imp = -perp2_mass * cdot;
            ang_imp2 += imp;
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, perp2 * imp);
        }
        const Vec3 va = a->velocity + a->angular_velocity.cross(cached_ra);
        const Vec3 vb = b->velocity + b->angular_velocity.cross(cached_rb);
        const Vec3 imp = p2p_mass * (va - vb);
        p2p_impulse += imp;
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, imp);
    }

    float solve_position() override {
        if (!enabled || !a || !b)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 C = wb - wa;
        const float err = C.length();
        if (err > 1.0e-4f) {
            const Vec3 ra = wa - a->center_of_mass();
            const Vec3 rb = wb - b->center_of_mass();
            const Mat3 inv_ia = a->world_inverse_inertia_tensor();
            const Mat3 inv_ib = b->world_inverse_inertia_tensor();
            const Mat3 K = joint_detail::point_to_point_k(*a, inv_ia, ra, *b, inv_ib, rb);
            const Vec3 clamped = err > 0.2f ? (C * (0.2f / err)) : C;
            joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, mat3_inverse(K) * (-clamped));
        }
        return err;
    }
};

// ---------------------------------------------------------------------------
// 5. PrismaticJoint (3D slider: 2 lateral + 3 rotation + axis limit/motor)
// ---------------------------------------------------------------------------
struct PrismaticJoint : DistanceJoint {
    Vec3 local_axis_a{1.0f, 0.0f, 0.0f};
    Quat reference_rotation{};
    bool enable_limit{false};
    float lower_translation{0.0f};
    float upper_translation{0.0f};
    bool enable_motor{false};
    float motor_speed{0.0f};
    float max_motor_force{0.0f};

    Vec3 axis_world{1.0f, 0.0f, 0.0f};
    Vec3 perp1{0.0f, 1.0f, 0.0f};
    Vec3 perp2{0.0f, 0.0f, 1.0f};
    Mat3 ang_mass{Mat3::zero()};
    Vec3 ang_impulse{};
    Vec3 ang_bias{};
    float perp1_mass{0.0f}, perp2_mass{0.0f}, axis_mass{0.0f};
    float perp1_imp{0.0f}, perp2_imp{0.0f}, motor_imp{0.0f}, limit_imp{0.0f};
    float perp1_bias{0.0f}, perp2_bias{0.0f};
    float current_translation{0.0f};

    JointKind kind() const override { return JointKind::Prismatic; }
    std::uint8_t save_solver_state(float out[12]) const noexcept override {
        out[0] = ang_impulse.x;
        out[1] = ang_impulse.y;
        out[2] = ang_impulse.z;
        out[3] = perp1_imp;
        out[4] = perp2_imp;
        out[5] = motor_imp;
        out[6] = limit_imp;
        return 7;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 7) {
            ang_impulse = {in[0], in[1], in[2]};
            perp1_imp = in[3];
            perp2_imp = in[4];
            motor_imp = in[5];
            limit_imp = in[6];
        }
    }
    void clear_inactive_impulses() override {
        if (!enabled || !enable_motor) motor_imp = 0;
        if (!enabled || !enable_limit) limit_imp = 0;
    }

    float translation() const {
        if (!a || !b) return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 ax = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        return (wb - wa).dot(ax);
    }

    void prepare_velocity(float dt) override {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        cached_ra = wa - a->center_of_mass();
        cached_rb = wb - b->center_of_mass();

        axis_world = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        build_tangent_basis(axis_world, perp1, perp2);
        const Vec3 d = wb - wa;
        current_translation = d.dot(axis_world);
        perp1_bias = 0.2f * d.dot(perp1) / dt;
        perp2_bias = 0.2f * d.dot(perp2) / dt;

        auto axis_k = [&](const Vec3 &u) {
            const Vec3 ra_u = cached_ra.cross(u);
            const Vec3 rb_u = cached_rb.cross(u);
            const float k = joint_detail::linear_k(*a, *b, u) + ra_u.dot(cached_inv_ia * ra_u) + rb_u.dot(cached_inv_ib * rb_u);
            return k > 1.0e-12f ? 1.0f / k : 0.0f;
        };
        perp1_mass = axis_k(perp1);
        perp2_mass = axis_k(perp2);
        axis_mass = axis_k(axis_world);

        ang_mass = mat3_inverse(mat3_add(cached_inv_ia, cached_inv_ib));
        ang_bias = joint_detail::angular_error_world(a->transform.rotation, b->transform.rotation, reference_rotation) * (0.2f / dt);

        const Vec3 lin_warm = perp1 * perp1_imp + perp2 * perp2_imp +
                              axis_world * ((enable_motor ? motor_imp : 0.0f) + (enable_limit ? limit_imp : 0.0f));
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, lin_warm);
        joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, ang_impulse);
    }

    void solve_velocity(float dt) override {
        if (!enabled || !a || !b)
            return;
        auto rel_v = [&]() {
            return (b->velocity + b->angular_velocity.cross(cached_rb)) -
                   (a->velocity + a->angular_velocity.cross(cached_ra));
        };
        if (enable_motor && axis_mass > 0.0f) {
            const float cdot = axis_world.dot(rel_v()) - motor_speed;
            float imp = -axis_mass * cdot;
            const float old = motor_imp;
            const float max_i = max_motor_force * dt;
            motor_imp = std::clamp(old + imp, -max_i, max_i);
            imp = motor_imp - old;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, axis_world * imp);
        }
        if (enable_limit && axis_mass > 0.0f) {
            if (current_translation <= lower_translation) {
                const float cdot = axis_world.dot(rel_v());
                float imp = -axis_mass * (cdot + 0.2f * (current_translation - lower_translation) / dt);
                const float old = limit_imp;
                limit_imp = std::max(old + imp, 0.0f);
                imp = limit_imp - old;
                joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, axis_world * imp);
            } else if (current_translation >= upper_translation) {
                const float cdot = axis_world.dot(rel_v());
                float imp = -axis_mass * (cdot + 0.2f * (current_translation - upper_translation) / dt);
                const float old = limit_imp;
                limit_imp = std::min(old + imp, 0.0f);
                imp = limit_imp - old;
                joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, axis_world * imp);
            } else {
                limit_imp = 0.0f;
            }
        }
        if (perp1_mass > 0.0f) {
            const float imp = -perp1_mass * (perp1.dot(rel_v()) + perp1_bias);
            perp1_imp += imp;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, perp1 * imp);
        }
        if (perp2_mass > 0.0f) {
            const float imp = -perp2_mass * (perp2.dot(rel_v()) + perp2_bias);
            perp2_imp += imp;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, perp2 * imp);
        }
        const Vec3 dw = (b->angular_velocity - a->angular_velocity) + ang_bias;
        const Vec3 aimp = ang_mass * (-dw);
        ang_impulse += aimp;
        joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, aimp);
    }

    float solve_position() override {
        if (!enabled || !a || !b)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 ax = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        Vec3 p1{}, p2{};
        build_tangent_basis(ax, p1, p2);
        const Vec3 d = wb - wa;
        const Vec3 lat = p1 * d.dot(p1) + p2 * d.dot(p2);
        const float err = lat.length();
        if (err > 1.0e-4f) {
            const Vec3 ra = wa - a->center_of_mass();
            const Vec3 rb = wb - b->center_of_mass();
            const Mat3 inv_ia = a->world_inverse_inertia_tensor();
            const Mat3 inv_ib = b->world_inverse_inertia_tensor();
            const Mat3 K = joint_detail::point_to_point_k(*a, inv_ia, ra, *b, inv_ib, rb);
            const Vec3 clamped = err > 0.2f ? (lat * (0.2f / err)) : lat;
            joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, mat3_inverse(K) * (-clamped));
        }
        return err;
    }
};

// ---------------------------------------------------------------------------
// 6. WeldJoint (3D 6-DOF rigid/soft weld)
// ---------------------------------------------------------------------------
struct WeldJoint : DistanceJoint {
    Quat reference_rotation{};
    Vec3 p2p_impulse{};
    Vec3 ang_impulse{};
    Mat3 p2p_mass{Mat3::zero()};
    Mat3 ang_mass{Mat3::zero()};
    Vec3 ang_bias{};
    float ang_gamma{0.0f};

    JointKind kind() const override { return JointKind::Weld; }
    std::uint8_t save_solver_state(float out[12]) const noexcept override {
        out[0] = p2p_impulse.x;
        out[1] = p2p_impulse.y;
        out[2] = p2p_impulse.z;
        out[3] = ang_impulse.x;
        out[4] = ang_impulse.y;
        out[5] = ang_impulse.z;
        return 6;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 6) {
            p2p_impulse = {in[0], in[1], in[2]};
            ang_impulse = {in[3], in[4], in[5]};
        }
    }

    void prepare_velocity(float dt) override {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        cached_ra = transform_point(a->transform, anchor_a) - a->center_of_mass();
        cached_rb = transform_point(b->transform, anchor_b) - b->center_of_mass();
        p2p_mass = mat3_inverse(joint_detail::point_to_point_k(
            *a, cached_inv_ia, cached_ra, *b, cached_inv_ib, cached_rb));

        Mat3 K_ang = mat3_add(cached_inv_ia, cached_inv_ib);
        const Vec3 err = joint_detail::angular_error_world(a->transform.rotation, b->transform.rotation, reference_rotation);
        ang_gamma = 0.0f;
        if (hertz > 0.0f) {
            const float trace_k = (K_ang.m[0][0] + K_ang.m[1][1] + K_ang.m[2][2]) / 3.0f;
            const float m_eff = trace_k > 1.0e-12f ? 1.0f / trace_k : 0.0f;
            const float omega = kTwoPi * hertz;
            const float d = 2.0f * m_eff * damping_ratio * omega;
            const float k = m_eff * omega * omega;
            const float denom = dt * (d + dt * k);
            ang_gamma = denom > 0.0f ? 1.0f / denom : 0.0f;
            ang_bias = err * (dt * k * ang_gamma);
            K_ang.m[0][0] += ang_gamma;
            K_ang.m[1][1] += ang_gamma;
            K_ang.m[2][2] += ang_gamma;
        } else {
            ang_bias = err * (0.2f / dt);
        }
        ang_mass = mat3_inverse(K_ang);

        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, p2p_impulse);
        joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, ang_impulse);
    }

    void solve_velocity(float /*dt*/) override {
        if (!enabled || !a || !b)
            return;
        const Vec3 dw = (b->angular_velocity - a->angular_velocity) + ang_bias + ang_impulse * ang_gamma;
        const Vec3 aimp = ang_mass * (-dw);
        ang_impulse += aimp;
        joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, aimp);

        const Vec3 va = a->velocity + a->angular_velocity.cross(cached_ra);
        const Vec3 vb = b->velocity + b->angular_velocity.cross(cached_rb);
        const Vec3 limp = p2p_mass * (va - vb);
        p2p_impulse += limp;
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, limp);
    }

    float solve_position() override {
        if (!enabled || !a || !b)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 C = wb - wa;
        const float err = C.length();
        if (err > 1.0e-4f) {
            const Vec3 ra = wa - a->center_of_mass();
            const Vec3 rb = wb - b->center_of_mass();
            const Mat3 inv_ia = a->world_inverse_inertia_tensor();
            const Mat3 inv_ib = b->world_inverse_inertia_tensor();
            const Mat3 K = joint_detail::point_to_point_k(*a, inv_ia, ra, *b, inv_ib, rb);
            const Vec3 clamped = err > 0.2f ? (C * (0.2f / err)) : C;
            joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, mat3_inverse(K) * (-clamped));
        }
        return err;
    }
};

// ---------------------------------------------------------------------------
// 7. WheelJoint (3D suspension + lateral lock + optional spin motor)
// ---------------------------------------------------------------------------
struct WheelJoint : DistanceJoint {
    Vec3 local_axis_a{0.0f, 1.0f, 0.0f};
    Vec3 local_spin_axis_a{0.0f, 0.0f, 1.0f};
    bool enable_limit{false};
    float lower_translation{0.0f};
    float upper_translation{0.0f};
    bool enable_motor{false};
    float motor_speed{0.0f};
    float max_motor_torque{0.0f};

    Vec3 susp_axis{0.0f, 1.0f, 0.0f};
    Vec3 perp1{1.0f, 0.0f, 0.0f};
    Vec3 perp2{0.0f, 0.0f, 1.0f};
    Vec3 spin_axis{0.0f, 0.0f, 1.0f};
    float perp1_mass{0.0f}, perp2_mass{0.0f}, susp_mass{0.0f}, motor_mass{0.0f};
    float perp1_imp{0.0f}, perp2_imp{0.0f}, susp_imp{0.0f}, limit_imp{0.0f}, motor_imp{0.0f};
    float perp1_bias{0.0f}, perp2_bias{0.0f}, susp_bias{0.0f}, susp_gamma{0.0f};
    float current_translation{0.0f};

    JointKind kind() const override { return JointKind::Wheel; }
    std::uint8_t save_solver_state(float out[12]) const noexcept override {
        out[0] = perp1_imp;
        out[1] = perp2_imp;
        out[2] = susp_imp;
        out[3] = limit_imp;
        out[4] = motor_imp;
        return 5;
    }
    void load_solver_state(const float *in, std::uint8_t count) noexcept override {
        if (count >= 5) {
            perp1_imp = in[0];
            perp2_imp = in[1];
            susp_imp = in[2];
            limit_imp = in[3];
            motor_imp = in[4];
        }
    }
    void clear_inactive_impulses() override {
        if (!enabled || !enable_motor) motor_imp = 0;
        if (!enabled || !enable_limit) limit_imp = 0;
    }

    void prepare_velocity(float dt) override {
        if (!enabled || !a || !b || dt <= 0.0f)
            return;
        cached_inv_ia = a->world_inverse_inertia_tensor();
        cached_inv_ib = b->world_inverse_inertia_tensor();
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        cached_ra = wa - a->center_of_mass();
        cached_rb = wb - b->center_of_mass();

        susp_axis = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        spin_axis = quat_rotate(a->transform.rotation, local_spin_axis_a).normalized();
        build_tangent_basis(susp_axis, perp1, perp2);

        const Vec3 d = wb - wa;
        current_translation = d.dot(susp_axis);
        perp1_bias = 0.2f * d.dot(perp1) / dt;
        perp2_bias = 0.2f * d.dot(perp2) / dt;

        auto axis_k = [&](const Vec3 &u) {
            const Vec3 ra_u = cached_ra.cross(u);
            const Vec3 rb_u = cached_rb.cross(u);
            return joint_detail::linear_k(*a, *b, u) + ra_u.dot(cached_inv_ia * ra_u) + rb_u.dot(cached_inv_ib * rb_u);
        };
        const float kp1 = axis_k(perp1);
        const float kp2 = axis_k(perp2);
        perp1_mass = kp1 > 1.0e-12f ? 1.0f / kp1 : 0.0f;
        perp2_mass = kp2 > 1.0e-12f ? 1.0f / kp2 : 0.0f;

        float ks = axis_k(susp_axis);
        susp_gamma = 0.0f;
        susp_bias = 0.0f;
        if (hertz > 0.0f && ks > 1.0e-12f) {
            const float m_eff = 1.0f / ks;
            const float omega = kTwoPi * hertz;
            const float damp = 2.0f * m_eff * damping_ratio * omega;
            const float stiff = m_eff * omega * omega;
            const float denom = dt * (damp + dt * stiff);
            susp_gamma = denom > 0.0f ? 1.0f / denom : 0.0f;
            susp_bias = current_translation * dt * stiff * susp_gamma;
            ks += susp_gamma;
            susp_mass = 1.0f / ks;
        } else {
            susp_mass = 0.0f;
            susp_imp = 0.0f;
        }

        const Mat3 inv_i_sum = mat3_add(cached_inv_ia, cached_inv_ib);
        const float km = spin_axis.dot(inv_i_sum * spin_axis);
        motor_mass = km > 1.0e-12f ? 1.0f / km : 0.0f;

        const Vec3 lin_warm = perp1 * perp1_imp + perp2 * perp2_imp +
                              susp_axis * (susp_imp + (enable_limit ? limit_imp : 0.0f));
        joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, lin_warm);
        if (enable_motor)
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, spin_axis * motor_imp);
    }

    void solve_velocity(float dt) override {
        if (!enabled || !a || !b)
            return;
        auto rel_v = [&]() {
            return (b->velocity + b->angular_velocity.cross(cached_rb)) -
                   (a->velocity + a->angular_velocity.cross(cached_ra));
        };
        if (susp_mass > 0.0f) {
            const float cdot = susp_axis.dot(rel_v());
            const float imp = -susp_mass * (cdot + susp_bias + susp_gamma * susp_imp);
            susp_imp += imp;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, susp_axis * imp);
        }
        if (enable_motor && motor_mass > 0.0f) {
            const float cdot = spin_axis.dot(b->angular_velocity - a->angular_velocity) - motor_speed;
            float imp = -motor_mass * cdot;
            const float old = motor_imp;
            const float max_i = max_motor_torque * dt;
            motor_imp = std::clamp(old + imp, -max_i, max_i);
            imp = motor_imp - old;
            joint_detail::apply_angular_impulse(*a, *b, cached_inv_ia, cached_inv_ib, spin_axis * imp);
        }
        if (enable_limit) {
            const float ks_raw = joint_detail::linear_k(*a, *b, susp_axis);
            const float lim_m = ks_raw > 1.0e-12f ? 1.0f / ks_raw : 0.0f;
            if (lim_m > 0.0f && current_translation < lower_translation) {
                const float cdot = susp_axis.dot(rel_v());
                float imp = -lim_m * (cdot + 0.2f * (current_translation - lower_translation) / dt);
                const float old = limit_imp;
                limit_imp = std::max(old + imp, 0.0f);
                imp = limit_imp - old;
                joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, susp_axis * imp);
            } else if (lim_m > 0.0f && current_translation > upper_translation) {
                const float cdot = susp_axis.dot(rel_v());
                float imp = -lim_m * (cdot + 0.2f * (current_translation - upper_translation) / dt);
                const float old = limit_imp;
                limit_imp = std::min(old + imp, 0.0f);
                imp = limit_imp - old;
                joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, susp_axis * imp);
            } else {
                limit_imp = 0.0f;
            }
        }
        if (perp1_mass > 0.0f) {
            const float imp = -perp1_mass * (perp1.dot(rel_v()) + perp1_bias);
            perp1_imp += imp;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, perp1 * imp);
        }
        if (perp2_mass > 0.0f) {
            const float imp = -perp2_mass * (perp2.dot(rel_v()) + perp2_bias);
            perp2_imp += imp;
            joint_detail::apply_linear_angular_impulse(*a, *b, cached_ra, cached_rb, cached_inv_ia, cached_inv_ib, perp2 * imp);
        }
    }

    float solve_position() override {
        if (!enabled || !a || !b)
            return 0.0f;
        const Vec3 wa = transform_point(a->transform, anchor_a);
        const Vec3 wb = transform_point(b->transform, anchor_b);
        const Vec3 ax = quat_rotate(a->transform.rotation, local_axis_a).normalized();
        Vec3 p1{}, p2{};
        build_tangent_basis(ax, p1, p2);
        const Vec3 d = wb - wa;
        const Vec3 lat = p1 * d.dot(p1) + p2 * d.dot(p2);
        const float err = lat.length();
        if (err > 1.0e-4f) {
            const Vec3 ra = wa - a->center_of_mass();
            const Vec3 rb = wb - b->center_of_mass();
            const Mat3 inv_ia = a->world_inverse_inertia_tensor();
            const Mat3 inv_ib = b->world_inverse_inertia_tensor();
            const Mat3 K = joint_detail::point_to_point_k(*a, inv_ia, ra, *b, inv_ib, rb);
            const Vec3 clamped = err > 0.2f ? (lat * (0.2f / err)) : lat;
            joint_detail::apply_position_impulse(*a, *b, ra, rb, inv_ia, inv_ib, mat3_inverse(K) * (-clamped));
        }
        return err;
    }
};

} // namespace butter::physics3d
