#pragma once

#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <cstdint>
#include <span>

namespace butter::tools {

struct DebugColor {
    float r{1.0f}, g{1.0f}, b{1.0f}, a{1.0f};

    static constexpr DebugColor static_body() noexcept { return {0.6f, 0.6f, 0.6f, 1.0f}; }
    static constexpr DebugColor active_dynamic() noexcept { return {0.2f, 0.85f, 0.3f, 1.0f}; }
    static constexpr DebugColor sleeping_body() noexcept { return {0.25f, 0.55f, 0.95f, 1.0f}; }
    static constexpr DebugColor kinematic_body() noexcept { return {0.95f, 0.85f, 0.2f, 1.0f}; }
    static constexpr DebugColor trigger_body() noexcept { return {0.75f, 0.3f, 0.9f, 1.0f}; }
    static constexpr DebugColor contact_point() noexcept { return {0.95f, 0.2f, 0.2f, 1.0f}; }
    static constexpr DebugColor ccd_sweep() noexcept { return {1.0f, 0.55f, 0.1f, 1.0f}; }
    static constexpr DebugColor aabb_bounds() noexcept { return {0.4f, 0.8f, 0.8f, 0.6f}; }
    static constexpr DebugColor velocity_vector() noexcept { return {1.0f, 1.0f, 0.3f, 1.0f}; }
    static constexpr DebugColor joint_line() noexcept { return {0.3f, 0.9f, 0.9f, 1.0f}; }
};

enum DebugDrawFlags : std::uint32_t {
    DebugDrawNone = 0u,
    DebugDrawShapes = 1u << 0,
    DebugDrawAABBs = 1u << 1,
    DebugDrawContacts = 1u << 2,
    DebugDrawVelocities = 1u << 3,
    DebugDrawCentersOfMass = 1u << 4,
    DebugDrawJoints = 1u << 5,
    DebugDrawCcd = 1u << 6,
    DebugDrawAll = 0xffffffffu
};

// Renderer-agnostic 2D debug draw interface.
struct DebugRenderer2D {
    virtual ~DebugRenderer2D() = default;
    virtual void draw_line(math::Vec2 a, math::Vec2 b, DebugColor color) = 0;
    virtual void draw_circle(math::Vec2 center, float radius, DebugColor color) = 0;
    virtual void draw_polygon(std::span<const math::Vec2> vertices, DebugColor color) {
        if (vertices.size() < 2) return;
        for (std::size_t i = 0; i < vertices.size(); ++i)
            draw_line(vertices[i], vertices[(i + 1) % vertices.size()], color);
    }
    virtual void draw_point(math::Vec2 p, float size, DebugColor color) {
        draw_circle(p, size, color);
    }
};

// Renderer-agnostic 3D debug draw interface.
struct DebugRenderer3D {
    virtual ~DebugRenderer3D() = default;
    virtual void draw_line(math::Vec3 a, math::Vec3 b, DebugColor color) = 0;
    virtual void draw_sphere(math::Vec3 center, float radius, DebugColor color) = 0;
    virtual void draw_box(math::Vec3 center, math::Vec3 half_extents, math::Quat rotation, DebugColor color) = 0;
    virtual void draw_point(math::Vec3 p, float size, DebugColor color) {
        draw_sphere(p, size, color);
    }
};

inline DebugColor body_debug_color_2d(const physics2d::Body &b, bool is_trigger = false) noexcept {
    if (is_trigger || b.trigger) return DebugColor::trigger_body();
    if (b.type == physics2d::BodyType::Static) return DebugColor::static_body();
    if (b.type == physics2d::BodyType::Kinematic) return DebugColor::kinematic_body();
    return b.sleeping ? DebugColor::sleeping_body() : DebugColor::active_dynamic();
}

inline DebugColor body_debug_color_3d(const physics3d::Body &b, bool is_trigger = false) noexcept {
    if (is_trigger || b.trigger) return DebugColor::trigger_body();
    if (b.type == physics3d::BodyType::Static) return DebugColor::static_body();
    if (b.type == physics3d::BodyType::Kinematic) return DebugColor::kinematic_body();
    return b.sleeping ? DebugColor::sleeping_body() : DebugColor::active_dynamic();
}

inline void debug_draw(const physics2d::World &world, DebugRenderer2D &renderer,
                       std::uint32_t flags = DebugDrawAll) {
    auto draw_shape = [&](const physics2d::Shape &shape, const physics2d::Transform &t, DebugColor col) {
        if (const auto *c = std::get_if<physics2d::Circle>(&shape)) {
            renderer.draw_circle(t.position, c->radius, col);
        } else if (const auto *m = std::get_if<physics2d::Mesh>(&shape)) {
            for (const auto &tri : m->triangles) {
                const auto verts = physics2d::world_vertices(physics2d::Shape{tri}, t);
                renderer.draw_polygon(verts, col);
            }
        } else {
            const auto verts = physics2d::world_vertices(shape, t);
            renderer.draw_polygon(verts, col);
        }
    };

    world.for_each_body([&](const physics2d::Body &b) {
        if (flags & DebugDrawShapes) {
            if (b.use_default_shape) {
                draw_shape(b.shape, b.transform, body_debug_color_2d(b));
            } else {
                for (const auto &f : b.fixtures)
                    if (f) draw_shape(f->shape, physics2d::fixture_transform(*f), body_debug_color_2d(b, f->trigger));
            }
        }
        if (flags & DebugDrawAABBs) {
            const auto aabb = b.use_default_shape
                                  ? physics2d::compute_aabb(b.shape, b.transform)
                                  : (!b.fixtures.empty()
                                         ? physics2d::compute_aabb(b.fixtures[0]->shape,
                                                                   physics2d::fixture_transform(*b.fixtures[0]))
                                         : physics2d::AABB{b.transform.position, b.transform.position});
            const math::Vec2 corners[4] = {
                aabb.min, {aabb.max.x, aabb.min.y}, aabb.max, {aabb.min.x, aabb.max.y}};
            renderer.draw_polygon(corners, DebugColor::aabb_bounds());
        }
        if ((flags & DebugDrawVelocities) && b.type != physics2d::BodyType::Static &&
            b.velocity.length_squared() > 1e-6f) {
            renderer.draw_line(b.transform.position, b.transform.position + b.velocity * 0.1f,
                               DebugColor::velocity_vector());
        }
        if (flags & DebugDrawCentersOfMass) {
            renderer.draw_point(b.center_of_mass(), 0.04f, DebugColor::contact_point());
        }
    });

    if (flags & DebugDrawJoints) {
        world.for_each_joint([&](const physics2d::DistanceJoint &j) {
            if (!j.a || !j.b) return;
            const auto pa = j.a->transform.position +
                            physics2d::rotate(j.anchor_a, physics2d::Rot(j.a->transform.angle));
            const auto pb = j.b->transform.position +
                            physics2d::rotate(j.anchor_b, physics2d::Rot(j.b->transform.angle));
            renderer.draw_line(pa, pb, DebugColor::joint_line());
        });
    }
}

inline void debug_draw(const physics3d::World &world, DebugRenderer3D &renderer,
                       std::uint32_t flags = DebugDrawAll) {
    auto draw_shape = [&](const physics3d::Shape &shape, const physics3d::Transform &t, DebugColor col) {
        if (const auto *s = std::get_if<physics3d::Sphere>(&shape)) {
            renderer.draw_sphere(t.position, s->radius, col);
        } else if (const auto *bx = std::get_if<physics3d::Box>(&shape)) {
            renderer.draw_box(t.position, bx->half_extents, t.rotation, col);
        } else if (const auto *cap = std::get_if<physics3d::Capsule>(&shape)) {
            const math::Vec3 axis = physics3d::quat_rotate(t.rotation, {0, cap->half_length, 0});
            renderer.draw_sphere(t.position + axis, cap->radius, col);
            renderer.draw_sphere(t.position - axis, cap->radius, col);
            renderer.draw_line(t.position - axis, t.position + axis, col);
        } else {
            const auto aabb = physics3d::compute_aabb(shape, t);
            renderer.draw_box(aabb.center(), aabb.extents() * 0.5f, math::Quat::identity(), col);
        }
    };

    world.for_each_body([&](const physics3d::Body &b) {
        if (flags & DebugDrawShapes) {
            if (b.use_default_shape) {
                draw_shape(b.shape, b.transform, body_debug_color_3d(b));
            } else {
                for (const auto &f : b.fixtures)
                    if (f) draw_shape(f->shape, physics3d::fixture_transform(*f), body_debug_color_3d(b, f->trigger));
            }
        }
        if (flags & DebugDrawAABBs) {
            const auto aabb = b.use_default_shape
                                  ? physics3d::compute_aabb(b.shape, b.transform)
                                  : (!b.fixtures.empty()
                                         ? physics3d::compute_aabb(b.fixtures[0]->shape,
                                                                   physics3d::fixture_transform(*b.fixtures[0]))
                                         : math::AABB{b.transform.position, b.transform.position});
            renderer.draw_box(aabb.center(), aabb.extents() * 0.5f, math::Quat::identity(),
                              DebugColor::aabb_bounds());
        }
        if ((flags & DebugDrawVelocities) && b.type != physics3d::BodyType::Static &&
            b.velocity.length_squared() > 1e-6f) {
            renderer.draw_line(b.transform.position, b.transform.position + b.velocity * 0.1f,
                               DebugColor::velocity_vector());
        }
        if (flags & DebugDrawCentersOfMass) {
            renderer.draw_point(b.center_of_mass(), 0.04f, DebugColor::contact_point());
        }
    });

    if (flags & DebugDrawJoints) {
        world.for_each_joint([&](const physics3d::DistanceJoint &j) {
            if (!j.a || !j.b) return;
            const auto pa = physics3d::transform_point(j.a->transform, j.anchor_a);
            const auto pb = physics3d::transform_point(j.b->transform, j.anchor_b);
            renderer.draw_line(pa, pb, DebugColor::joint_line());
        });
    }
}

} // namespace butter::tools
