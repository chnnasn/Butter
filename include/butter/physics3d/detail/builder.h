#pragma once

#include "butter/physics3d/detail/body.h"
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace butter::physics3d {

class World;

class BodyBuilder {
  public:
    explicit BodyBuilder(World &world) : world_(world) {}

    BodyBuilder &bullet(bool value = true) { bullet_ = value; return *this; }
    BodyBuilder &dynamic() { type_ = BodyType::Dynamic; return *this; }
    BodyBuilder &kinematic() { type_ = BodyType::Kinematic; mass_ = 0.0f; return *this; }
    BodyBuilder &static_body() { type_ = BodyType::Static; mass_ = 0.0f; return *this; }

    BodyBuilder &at(float x, float y, float z) { position_ = {x, y, z}; return *this; }
    BodyBuilder &at(const Vec3 &pos) { position_ = pos; return *this; }

    BodyBuilder &rotated(float rx, float ry, float rz) {
        rotation_ = Quat::from_euler(rx, ry, rz).normalized();
        return *this;
    }
    BodyBuilder &rotated(const Quat &q) { rotation_ = q.normalized(); return *this; }

    BodyBuilder &mass(float value) { mass_ = std::max(value, 0.0001f); return *this; }
    BodyBuilder &density(float value) { density_ = std::max(value, 0.0f); return *this; }

    BodyBuilder &sphere(float radius) { shape_ = Sphere{radius}; return *this; }
    BodyBuilder &box(float hx, float hy, float hz) { shape_ = Box{{hx, hy, hz}}; return *this; }
    BodyBuilder &box(const Vec3 &half_extents) { shape_ = Box{half_extents}; return *this; }
    BodyBuilder &capsule(float radius, float half_length) { shape_ = Capsule{radius, half_length}; return *this; }
    BodyBuilder &convex(std::vector<Vec3> vertices) { shape_ = Convex{std::move(vertices)}; return *this; }
    BodyBuilder &mesh(std::vector<Vec3> vertices, std::vector<Mesh::Triangle> triangles) {
        shape_ = Mesh{std::move(vertices), std::move(triangles)};
        return *this;
    }
    BodyBuilder &heightfield(int columns, int rows, float spacing, const std::vector<float> &heights) {
        shape_ = Heightfield{columns, rows, spacing, heights};
        return *this;
    }

    BodyBuilder &velocity(float x, float y, float z) { velocity_ = {x, y, z}; return *this; }
    BodyBuilder &velocity(const Vec3 &v) { velocity_ = v; return *this; }
    BodyBuilder &moving(float x, float y, float z) { return velocity(x, y, z); }
    BodyBuilder &angular_velocity(float x, float y, float z) { angular_velocity_ = {x, y, z}; return *this; }
    BodyBuilder &angular_velocity(const Vec3 &w) { angular_velocity_ = w; return *this; }

    BodyBuilder &collision_filter(std::uint32_t group, std::uint32_t mask) {
        group_ = group;
        mask_ = mask;
        return *this;
    }
    BodyBuilder &friction(float value) { material_.friction = value; return *this; }
    BodyBuilder &restitution(float value) { material_.restitution = value; return *this; }
    BodyBuilder &bounciness(float value) { return restitution(value); }
    BodyBuilder &trigger(bool value = true) { trigger_ = value; return *this; }
    BodyBuilder &lock_translation(bool x, bool y, bool z) {
        linear_lock_mask_ = Body::axis_mask(x, y, z);
        return *this;
    }
    BodyBuilder &fixed_rotation(bool value = true) { fixed_rotation_ = value; return *this; }
    BodyBuilder &gravity_enabled(bool value) { gravity_enabled_ = value; return *this; }
    BodyBuilder &damping(float linear, float angular = 0.02f) {
        linear_damping_ = linear;
        angular_damping_ = angular;
        return *this;
    }

    Body &build();

  private:
    World &world_;
    BodyType type_{BodyType::Dynamic};
    Vec3 position_{};
    Quat rotation_{};
    float mass_{1.0f};
    Vec3 velocity_{};
    Vec3 angular_velocity_{};
    Shape shape_{Sphere{}};
    Material material_{};
    bool trigger_{false};
    bool bullet_{false};
    bool fixed_rotation_{false};
    std::uint8_t linear_lock_mask_{0};
    bool gravity_enabled_{true};
    float linear_damping_{0.02f};
    float angular_damping_{0.02f};
    float density_{-1.0f};
    std::uint32_t group_{1};
    std::uint32_t mask_{0xffffffffu};
};

} // namespace butter::physics3d
