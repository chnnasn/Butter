#pragma once

#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace butter::extensions {

// 3D Buoyancy Volume with submerged-fraction integration, center-of-buoyancy torque,
// water flow velocity, and linear/angular drag.
class BuoyancyVolume3D {
  public:
    math::Vec3 center{0.0f, 0.0f, 0.0f};
    math::Vec3 half_extents{10.0f, 2.5f, 10.0f};
    float fluid_density{1000.0f};
    float linear_drag{1.5f};
    float angular_drag{0.8f};
    math::Vec3 flow_velocity{0.0f, 0.0f, 0.0f};
    math::Vec3 gravity_override{0.0f, 0.0f, 0.0f};
    bool use_gravity_override{false};

    class Builder;
    static Builder create() noexcept;

    math::AABB bounds() const noexcept {
        return {center - half_extents, center + half_extents};
    }

    // Applies buoyancy and fluid drag forces to all overlapping dynamic bodies.
    // Returns number of bodies affected.
    std::size_t apply(physics3d::World &world, float dt) const {
        if (dt <= 0.0f)
            return 0;
        const math::AABB vol = bounds();
        const math::Vec3 grav = use_gravity_override ? gravity_override : world.config().gravity;
        const float grav_mag = grav.length();
        const math::Vec3 up = grav_mag > 1e-6f ? (-grav / grav_mag) : math::Vec3{0.0f, 1.0f, 0.0f};

        std::size_t affected = 0;
        auto candidates = world.query_aabb(vol);
        for (physics3d::Body *body : candidates) {
            if (!body || body->type != physics3d::BodyType::Dynamic || body->trigger)
                continue;
            const math::AABB ba = physics3d::compute_aabb(body->shape, body->transform);
            const math::Vec3 ov_min{
                std::max(vol.min.x, ba.min.x),
                std::max(vol.min.y, ba.min.y),
                std::max(vol.min.z, ba.min.z),
            };
            const math::Vec3 ov_max{
                std::min(vol.max.x, ba.max.x),
                std::min(vol.max.y, ba.max.y),
                std::min(vol.max.z, ba.max.z),
            };
            const math::Vec3 ov_size = ov_max - ov_min;
            if (ov_size.x <= 0.0f || ov_size.y <= 0.0f || ov_size.z <= 0.0f)
                continue;

            const math::Vec3 body_size = ba.max - ba.min;
            const float body_aabb_vol = std::max(1e-6f, body_size.x * body_size.y * body_size.z);
            const float submerged_vol = ov_size.x * ov_size.y * ov_size.z;
            const float submerged_fraction = std::clamp(submerged_vol / body_aabb_vol, 0.0f, 1.0f);
            if (submerged_fraction <= 0.0f)
                continue;

            // Approximate displaced volume from body mass/density or AABB overlap.
            const float effective_volume = std::max(submerged_vol,
                (body->mass > 0.0f ? (body->mass / std::max(1.0f, body->material.density * 1000.0f)) * submerged_fraction : submerged_vol));
            const float displaced_volume = std::min(submerged_vol, effective_volume);
            const math::Vec3 buoyancy_force = up * (fluid_density * displaced_volume * grav_mag);
            const math::Vec3 buoyancy_center = (ov_min + ov_max) * 0.5f;

            body->apply_force_at_point(buoyancy_force, buoyancy_center);

            // Relative velocity linear drag and angular drag.
            const math::Vec3 rel_vel = body->velocity - flow_velocity;
            const math::Vec3 drag_force = -rel_vel * (linear_drag * submerged_fraction * body->mass);
            body->apply_force(drag_force);

            const math::Vec3 drag_torque = -body->angular_velocity * (angular_drag * submerged_fraction);
            body->apply_torque(drag_torque);

            body->wake();
            ++affected;
        }
        return affected;
    }
};

class BuoyancyVolume3D::Builder {
  public:
    Builder &at(float x, float y, float z) noexcept { v_.center = {x, y, z}; return *this; }
    Builder &at(math::Vec3 c) noexcept { v_.center = c; return *this; }
    Builder &box(float hx, float hy, float hz) noexcept { v_.half_extents = {hx, hy, hz}; return *this; }
    Builder &density(float d) noexcept { v_.fluid_density = d; return *this; }
    Builder &linear_drag(float d) noexcept { v_.linear_drag = d; return *this; }
    Builder &angular_drag(float d) noexcept { v_.angular_drag = d; return *this; }
    Builder &flow(math::Vec3 vel) noexcept { v_.flow_velocity = vel; return *this; }
    Builder &gravity(math::Vec3 g) noexcept { v_.gravity_override = g; v_.use_gravity_override = true; return *this; }
    BuoyancyVolume3D build() const noexcept { return v_; }

  private:
    BuoyancyVolume3D v_{};
};

inline BuoyancyVolume3D::Builder BuoyancyVolume3D::create() noexcept { return {}; }

// Directional wind field with optional spatial bounds and sinusoidal gusts.
struct WindField3D {
    math::Vec3 direction{1.0f, 0.0f, 0.0f};
    float strength{10.0f};
    float gust_amplitude{0.0f};
    float gust_frequency{1.0f};
    bool bounded{false};
    math::AABB bounds{{-1e6f, -1e6f, -1e6f}, {1e6f, 1e6f, 1e6f}};

    std::size_t apply(physics3d::World &world, float time_seconds) const {
        const math::Vec3 dir = direction.length_squared() > 1e-8f ? direction.normalized() : math::Vec3{1.0f, 0.0f, 0.0f};
        const float mag = strength + gust_amplitude * std::sin(time_seconds * gust_frequency * 6.28318530718f);
        const math::Vec3 force = dir * mag;
        std::size_t count = 0;
        world.for_each_body([&](physics3d::Body &b) {
            if (b.type != physics3d::BodyType::Dynamic || b.trigger)
                return;
            if (bounded && !bounds.overlaps(physics3d::compute_aabb(b.shape, b.transform)))
                return;
            b.apply_force(force);
            b.wake();
            ++count;
        });
        return count;
    }
};

// Local area gravity / point attractor volume in 3D.
struct AreaGravity3D {
    math::Vec3 center{0.0f, 0.0f, 0.0f};
    float radius{10.0f};
    math::Vec3 directional_acceleration{0.0f, -9.81f, 0.0f};
    bool radial{false};
    float radial_acceleration{-9.81f}; // negative attracts toward center

    std::size_t apply(physics3d::World &world) const {
        const float r2 = radius * radius;
        std::size_t count = 0;
        world.for_each_body([&](physics3d::Body &b) {
            if (b.type != physics3d::BodyType::Dynamic || b.trigger)
                return;
            const math::Vec3 delta = b.transform.position - center;
            const float d2 = delta.length_squared();
            if (d2 > r2)
                return;
            if (radial) {
                const float d = std::sqrt(d2);
                if (d > 1e-5f)
                    b.apply_force((delta / d) * (radial_acceleration * b.mass));
            } else {
                b.apply_force(directional_acceleration * b.mass);
            }
            b.wake();
            ++count;
        });
        return count;
    }
};

// Radial explosion impulse in 3D with linear distance falloff and optional upward lift.
inline std::size_t apply_explosion_3d(physics3d::World &world, math::Vec3 center, float radius,
                                      float impulse, float upward_modifier = 0.0f) {
    if (radius <= 0.0f || impulse == 0.0f)
        return 0;
    const math::AABB area{center - math::Vec3{radius, radius, radius},
                          center + math::Vec3{radius, radius, radius}};
    auto candidates = world.query_aabb(area);
    std::size_t affected = 0;
    for (physics3d::Body *b : candidates) {
        if (!b || b->type != physics3d::BodyType::Dynamic || b->trigger)
            continue;
        const math::Vec3 diff = b->transform.position - center;
        const float dist = diff.length();
        if (dist >= radius)
            continue;
        const float falloff = 1.0f - (dist / radius);
        math::Vec3 dir = dist > 1e-5f ? (diff / dist) : math::Vec3{0.0f, 1.0f, 0.0f};
        if (upward_modifier != 0.0f) {
            dir.y += upward_modifier;
            if (dir.length_squared() > 1e-8f)
                dir = dir.normalized();
        }
        b->apply_impulse(dir * (impulse * falloff));
        b->wake();
        ++affected;
    }
    return affected;
}

} // namespace butter::extensions
