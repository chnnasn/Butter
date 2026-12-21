#pragma once

#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

namespace butter::extensions {

// Base interface for user-defined 2D constraints solved alongside Butter 2D worlds.
struct CustomConstraint2D {
    virtual ~CustomConstraint2D() = default;
    virtual void prepare(float /*dt*/) {}
    virtual void solve_velocity(float dt) = 0;
    virtual void solve_position() {}
    virtual bool is_broken() const noexcept { return false; }
};

// Base interface for user-defined 3D constraints solved alongside Butter 3D worlds.
struct CustomConstraint3D {
    virtual ~CustomConstraint3D() = default;
    virtual void prepare(float /*dt*/) {}
    virtual void solve_velocity(float dt) = 0;
    virtual void solve_position() {}
    virtual bool is_broken() const noexcept { return false; }
};

// 2D Gear constraint coupling angular velocities of two bodies: w_a + ratio * w_b = 0.
class GearConstraint2D final : public CustomConstraint2D {
  public:
    physics2d::Body *body_a{nullptr};
    physics2d::Body *body_b{nullptr};
    float ratio{1.0f};
    float max_torque{0.0f}; // 0 = unlimited
    bool broken{false};

    GearConstraint2D(physics2d::Body &a, physics2d::Body &b, float gear_ratio = 1.0f) noexcept
        : body_a(&a), body_b(&b), ratio(gear_ratio) {}

    void solve_velocity(float dt) override {
        if (broken || !body_a || !body_b || dt <= 0.0f)
            return;
        const float ia = body_a->type == physics2d::BodyType::Dynamic ? body_a->inverse_inertia : 0.0f;
        const float ib = body_b->type == physics2d::BodyType::Dynamic ? body_b->inverse_inertia : 0.0f;
        const float k = ia + ratio * ratio * ib;
        if (k <= 1e-8f)
            return;
        const float cdot = body_a->angular_velocity + ratio * body_b->angular_velocity;
        float lambda = -cdot / k;
        if (max_torque > 0.0f) {
            const float limit = max_torque * dt;
            if (std::abs(lambda) > limit)
                lambda = std::clamp(lambda, -limit, limit);
        }
        body_a->angular_velocity += ia * lambda;
        body_b->angular_velocity += ib * ratio * lambda;
    }

    bool is_broken() const noexcept override { return broken; }
};

// 3D Cone-Twist angular constraint limiting swing angle and twist angle between two bodies.
class ConeTwistConstraint3D final : public CustomConstraint3D {
  public:
    physics3d::Body *body_a{nullptr};
    physics3d::Body *body_b{nullptr};
    float swing_limit{0.78539816f};
    float twist_limit{0.52359878f};
    float stiffness{0.6f};
    bool broken{false};

    ConeTwistConstraint3D(physics3d::Body &a, physics3d::Body &b,
                          float swing_rad = 0.78539816f, float twist_rad = 0.52359878f) noexcept
        : body_a(&a), body_b(&b), swing_limit(swing_rad), twist_limit(twist_rad) {}

    void solve_velocity(float dt) override {
        if (broken || !body_a || !body_b || dt <= 0.0f)
            return;
        const math::Quat q_rel = (body_a->transform.rotation.conjugate() * body_b->transform.rotation).normalized();
        const float w_abs = std::clamp(std::abs(q_rel.w), 0.0f, 1.0f);
        const float angle = 2.0f * std::acos(w_abs);
        const float limit = std::min(swing_limit, std::max(twist_limit, 0.05f));
        if (angle <= limit)
            return;
        const float sin_half = std::sqrt(std::max(0.0f, 1.0f - w_abs * w_abs));
        if (sin_half < 1e-5f)
            return;
        const float sign = q_rel.w < 0.0f ? -1.0f : 1.0f;
        const math::Vec3 axis_local{sign * q_rel.x / sin_half, sign * q_rel.y / sin_half, sign * q_rel.z / sin_half};
        const math::Vec3 axis_w = physics3d::quat_rotate(body_a->transform.rotation, axis_local);
        const float excess = angle - limit;
        const float corr = (excess * stiffness) / dt;
        const bool da = body_a->type == physics3d::BodyType::Dynamic;
        const bool db = body_b->type == physics3d::BodyType::Dynamic;
        if (da && db) {
            body_a->angular_velocity += axis_w * (corr * 0.5f);
            body_b->angular_velocity -= axis_w * (corr * 0.5f);
        } else if (db) {
            body_b->angular_velocity -= axis_w * corr;
        } else if (da) {
            body_a->angular_velocity += axis_w * corr;
        }
    }

    bool is_broken() const noexcept override { return broken; }
};

// 3D Angular Motor constraint driving relative angular velocity along a world/local axis.
class MotorConstraint3D final : public CustomConstraint3D {
  public:
    physics3d::Body *body_a{nullptr};
    physics3d::Body *body_b{nullptr};
    math::Vec3 axis_local_a{0.0f, 1.0f, 0.0f};
    float target_angular_speed{0.0f};
    float max_torque{100.0f};

    MotorConstraint3D(physics3d::Body &a, physics3d::Body &b, math::Vec3 axis = {0.0f, 1.0f, 0.0f},
                      float target_speed = 0.0f, float torque_limit = 100.0f) noexcept
        : body_a(&a), body_b(&b), axis_local_a(axis), target_angular_speed(target_speed), max_torque(torque_limit) {}

    void solve_velocity(float dt) override {
        if (!body_a || !body_b || dt <= 0.0f)
            return;
        const math::Vec3 axis_w = physics3d::quat_rotate(body_a->transform.rotation, axis_local_a).normalized();
        const float rel_w = (body_b->angular_velocity - body_a->angular_velocity).dot(axis_w);
        const float err = target_angular_speed - rel_w;
        const float max_impulse = max_torque * dt;
        const float impulse = std::clamp(err, -max_impulse, max_impulse);
        if (body_a->type == physics3d::BodyType::Dynamic) {
            body_a->angular_velocity -= axis_w * (impulse * 0.5f);
            body_a->wake();
        }
        if (body_b->type == physics3d::BodyType::Dynamic) {
            body_b->angular_velocity += axis_w * (impulse * 0.5f);
            body_b->wake();
        }
    }
};

class CustomConstraintSolver2D {
  public:
    void add(std::shared_ptr<CustomConstraint2D> c) { constraints_.push_back(std::move(c)); }
    void clear() { constraints_.clear(); }
    std::size_t size() const noexcept { return constraints_.size(); }

    void solve(float dt, int iterations = 4) {
        for (auto &c : constraints_)
            if (c && !c->is_broken())
                c->prepare(dt);
        for (int i = 0; i < std::max(1, iterations); ++i)
            for (auto &c : constraints_)
                if (c && !c->is_broken())
                    c->solve_velocity(dt);
        for (auto &c : constraints_)
            if (c && !c->is_broken())
                c->solve_position();
    }

  private:
    std::vector<std::shared_ptr<CustomConstraint2D>> constraints_;
};

class CustomConstraintSolver3D {
  public:
    void add(std::shared_ptr<CustomConstraint3D> c) { constraints_.push_back(std::move(c)); }
    void clear() { constraints_.clear(); }
    std::size_t size() const noexcept { return constraints_.size(); }

    void solve(float dt, int iterations = 4) {
        for (auto &c : constraints_)
            if (c && !c->is_broken())
                c->prepare(dt);
        for (int i = 0; i < std::max(1, iterations); ++i)
            for (auto &c : constraints_)
                if (c && !c->is_broken())
                    c->solve_velocity(dt);
        for (auto &c : constraints_)
            if (c && !c->is_broken())
                c->solve_position();
    }

  private:
    std::vector<std::shared_ptr<CustomConstraint3D>> constraints_;
};

} // namespace butter::extensions
