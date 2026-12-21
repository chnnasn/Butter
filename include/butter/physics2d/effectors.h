#pragma once

#include "butter/physics2d/world.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace butter::physics2d {

// One-Way Platform / Platform Effector 2D:
// Allows bodies to pass through from below and land solidly from above.
struct PlatformEffector2D {
    const Body *platform{nullptr};
    Vec2 surface_normal{0.0f, 1.0f};
    float surface_arc_cos{0.5f}; // ~60 deg half-arc around surface_normal
    float tolerance{0.02f};
    std::vector<const Body *> drop_through_bodies;

    void allow_drop_through(const Body &body) {
        if (std::find(drop_through_bodies.begin(), drop_through_bodies.end(), &body) ==
            drop_through_bodies.end())
            drop_through_bodies.push_back(&body);
    }
    void clear_drop_through(const Body &body) {
        std::erase(drop_through_bodies, &body);
    }

    // Call inside World::on_pre_solve to filter one-way platform contacts.
    void apply_pre_solve(World::PreSolveContact &contact) const {
        if (!platform || (contact.body_a != platform && contact.body_b != platform))
            return;
        const bool plat_is_a = (contact.body_a == platform);
        const Body *other = plat_is_a ? contact.body_b : contact.body_a;
        if (std::find(drop_through_bodies.begin(), drop_through_bodies.end(), other) !=
            drop_through_bodies.end()) {
            contact.enabled = false;
            return;
        }
        // Contact normal points from A to B.
        const Vec2 plat_to_other = plat_is_a ? contact.normal : -contact.normal;
        const Vec2 n = surface_normal.length_squared() > 1e-8f ? surface_normal.normalized() : Vec2{0, 1};
        if (plat_to_other.dot(n) < surface_arc_cos) {
            contact.enabled = false;
            return;
        }
        // Check relative velocity: if other is moving upward through the platform, disable.
        const Vec2 rel_v = other->velocity - platform->velocity;
        if (rel_v.dot(n) > 0.05f && contact.separation < -tolerance) {
            contact.enabled = false;
        }
    }
};

// Conveyor belt / Surface Effector 2D: accelerates touching dynamic bodies along tangent.
struct SurfaceEffector2D {
    const Body *surface{nullptr};
    float speed{4.0f};
    float force_scale{20.0f};
    Vec2 tangent{1.0f, 0.0f};

    void apply(World &world, float dt) const {
        if (!surface || dt <= 0.0f)
            return;
        const Vec2 t = tangent.length_squared() > 1e-8f ? tangent.normalized() : Vec2{1, 0};
        const AABB box = compute_aabb(surface->shape, surface->transform);
        const AABB expanded{box.min - Vec2{0.05f, 0.05f}, box.max + Vec2{0.05f, 0.05f}};
        for (Body *b : world.query_aabb(expanded)) {
            if (!b || b == surface || b->type != BodyType::Dynamic)
                continue;
            const float current = b->velocity.dot(t);
            const float dv = speed - current;
            const float impulse = std::clamp(dv * b->mass, -force_scale * dt, force_scale * dt);
            b->wake();
            b->velocity += t * (impulse * b->inverse_mass);
        }
    }
};

// Directional force / wind / gravity override zone inside an AABB.
struct AreaEffector2D {
    AABB bounds{};
    Vec2 force_direction{1.0f, 0.0f};
    float force_magnitude{10.0f};
    float linear_drag{0.0f};
    float angular_drag{0.0f};
    bool acceleration_mode{false}; // true => independent of mass

    void apply(World &world, float dt) const {
        if (dt <= 0.0f)
            return;
        const Vec2 dir = force_direction.length_squared() > 1e-8f ? force_direction.normalized() : Vec2{0, 0};
        for (Body *b : world.query_aabb(bounds)) {
            if (!b || b->type != BodyType::Dynamic || b->inverse_mass <= 0.0f)
                continue;
            b->wake();
            const Vec2 f = dir * (acceleration_mode ? force_magnitude * b->mass : force_magnitude);
            b->force += f;
            if (linear_drag > 0.0f)
                b->force -= b->velocity * (linear_drag * b->mass);
            if (angular_drag > 0.0f)
                b->torque -= b->angular_velocity * (angular_drag * b->inertia);
        }
    }
};

// Radial attractor / repulsor / explosion impulse effector.
struct PointEffector2D {
    Vec2 center{};
    float radius{5.0f};
    float force_magnitude{20.0f}; // positive = attract, negative = repel
    bool inverse_square{false};
    float min_distance{0.25f};

    void apply(World &world) const {
        if (radius <= 0.0f)
            return;
        const AABB area{center - Vec2{radius, radius}, center + Vec2{radius, radius}};
        const float r2 = radius * radius;
        for (Body *b : world.query_aabb(area)) {
            if (!b || b->type != BodyType::Dynamic || b->inverse_mass <= 0.0f)
                continue;
            const Vec2 diff = center - b->transform.position;
            const float d2 = diff.length_squared();
            if (d2 > r2 || d2 < 1e-10f)
                continue;
            const float d = std::max(std::sqrt(d2), min_distance);
            const Vec2 dir = diff / std::sqrt(d2);
            const float falloff = inverse_square ? (1.0f / (d * d)) : std::max(0.0f, 1.0f - d / radius);
            b->wake();
            b->force += dir * (force_magnitude * falloff);
        }
    }

    // Instant radial explosion impulse.
    void apply_explosion_impulse(World &world, float impulse_magnitude) const {
        if (radius <= 0.0f)
            return;
        const AABB area{center - Vec2{radius, radius}, center + Vec2{radius, radius}};
        const float r2 = radius * radius;
        for (Body *b : world.query_aabb(area)) {
            if (!b || b->type != BodyType::Dynamic || b->inverse_mass <= 0.0f)
                continue;
            const Vec2 diff = b->transform.position - center;
            const float d2 = diff.length_squared();
            if (d2 > r2)
                continue;
            const float d = std::sqrt(d2);
            const Vec2 dir = d > 1e-6f ? diff / d : Vec2{0, 1};
            const float falloff = std::max(0.0f, 1.0f - d / radius);
            b->wake();
            b->velocity += dir * (impulse_magnitude * falloff * b->inverse_mass);
        }
    }
};

// 2D Buoyancy / Fluid Volume effector with submerged fraction, flow, and drag.
struct BuoyancyEffector2D {
    AABB bounds{};
    float surface_level{0.0f};
    float fluid_density{2.0f};
    float linear_drag{1.5f};
    float angular_drag{0.8f};
    Vec2 flow_velocity{};

    void apply(World &world, Vec2 gravity = {0.0f, -9.81f}) const {
        for (Body *b : world.query_aabb(bounds)) {
            if (!b || b->type != BodyType::Dynamic || b->inverse_mass <= 0.0f)
                continue;
            const AABB bb = compute_aabb(b->shape, b->transform);
            const float height = std::max(1e-4f, bb.max.y - bb.min.y);
            const float submerged = std::clamp((surface_level - bb.min.y) / height, 0.0f, 1.0f);
            if (submerged <= 0.0f)
                continue;
            b->wake();
            const float body_density = std::max(1e-4f, b->material.density);
            const float displaced_mass = (b->mass / body_density) * fluid_density * submerged;
            b->force -= gravity * displaced_mass;
            const Vec2 rel_v = b->velocity - flow_velocity;
            b->force -= rel_v * (linear_drag * submerged * b->mass);
            b->torque -= b->angular_velocity * (angular_drag * submerged * b->inertia);
        }
    }
};

} // namespace butter::physics2d
