#pragma once

#include "butter/material.h"
#include "butter/physics3d/shapes.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace butter::physics3d {

enum class BodyType { Static, Dynamic, Kinematic };
enum class SolverMode { Impulse, PBD };

struct Body;

// Heap-owned mutation log shared between World and its Bodies so controlled
// setters can record touched slots in O(1) while staying valid across World moves.
struct MutationLog {
    static constexpr std::uint8_t kActivity = 1;
    static constexpr std::uint8_t kEdit = 2;
    std::vector<std::uint32_t> slots;
    std::vector<std::uint8_t> marked;

    void mark(std::uint32_t slot, std::uint8_t flags = kActivity | kEdit) {
        if (slot < marked.size()) {
            if (!marked[slot])
                slots.push_back(slot);
            marked[slot] |= flags;
            return;
        }
        marked.resize(slot + 1, 0);
        marked[slot] = flags;
        slots.push_back(slot);
    }

    void clear() {
        for (std::uint32_t s : slots)
            if (s < marked.size())
                marked[s] = 0;
        slots.clear();
    }
};

struct Fixture {
    Body *body{};
    Shape shape{Sphere{}};
    Transform local{};
    Material material{};
    float restitution_threshold{1.0f};
    bool trigger{false};
    std::uint32_t collision_group{1};
    std::uint32_t collision_mask{0xffffffffu};
    std::uint64_t user_data{};

    std::uint32_t geometry_version{0};
    std::uint32_t material_version{0};
    std::uint32_t filter_version{0};
    mutable std::uint64_t shape_hash_cache{0};
    mutable std::uint32_t shape_hash_epoch{0};

    Fixture &set_shape(Shape value);
    Fixture &set_local(Transform value);
    Fixture &set_material(const Material &value);
    Fixture &set_friction(float value);
    Fixture &set_restitution(float value);
    Fixture &set_density(float value);
    Fixture &set_filter(std::uint32_t group, std::uint32_t mask);
    Fixture &set_trigger(bool value = true);
};

struct Body {
    BodyType type{BodyType::Dynamic};
    Transform transform{};
    std::uint32_t slot{0};
    std::uint32_t identity_slot{0};
    MutationLog *mutation_log_{nullptr};

    void note_activity() const {
        if (mutation_log_)
            mutation_log_->mark(slot, MutationLog::kActivity);
    }
    void note_mutated() const {
        if (mutation_log_)
            mutation_log_->mark(slot, MutationLog::kActivity | MutationLog::kEdit);
    }

    std::uint32_t transform_version{0};
    std::uint32_t geometry_version{0};
    std::uint32_t material_version{0};
    std::uint32_t filter_version{0};
    mutable std::uint64_t shape_hash_cache{0};
    mutable std::uint32_t shape_hash_epoch{0};

    Vec3 velocity{};
    Vec3 angular_velocity{};
    float mass{1.0f};
    float inverse_mass{1.0f};
    Mat3 inertia{Mat3::identity()};
    Mat3 inverse_inertia{Mat3::identity()};
    Vec3 local_center{};
    float linear_damping{0.02f};
    float angular_damping{0.02f};
    Material material{};
    Shape shape{Sphere{}};
    bool trigger{false};
    std::uint32_t collision_group{1};
    std::uint32_t collision_mask{0xffffffffu};
    bool bullet{false};
    bool sleeping{false};
    int sleep_counter{0};
    std::uint64_t user_data{};
    bool use_default_shape{true};
    bool fixed_rotation{false};
    std::uint8_t angular_lock_mask{0}; // bit0=X, bit1=Y, bit2=Z
    std::uint8_t linear_lock_mask{0}; // World-space center-of-mass axes, same bits as angular_lock_mask.
    bool auto_mass{true};
    bool gravity_enabled{true};
    Vec3 force{};
    Vec3 torque{};
    std::vector<std::unique_ptr<Fixture>> fixtures;

    bool is_dynamic() const { return type == BodyType::Dynamic && inverse_mass > 0.0f && !sleeping; }
    bool is_static() const { return type == BodyType::Static; }
    bool is_kinematic() const { return type == BodyType::Kinematic; }

    static constexpr std::uint8_t axis_mask(bool x, bool y, bool z) {
        return std::uint8_t((x ? 1 : 0) | (y ? 2 : 0) | (z ? 4 : 0));
    }

    Vec3 project_linear(Vec3 v) const {
        if (linear_lock_mask & 1) v.x = 0;
        if (linear_lock_mask & 2) v.y = 0;
        if (linear_lock_mask & 4) v.z = 0;
        return v;
    }

    // n^T M^-1 n for a unit constraint direction. The caller can supply zero
    // inverse mass for sleeping bodies or bodies held during CCD.
    float directional_mass(const Vec3 &n, float inv_mass) const {
        return linear_lock_mask ? inv_mass * n.dot(project_linear(n)) : inv_mass;
    }

    Body &lock_translation(bool x, bool y, bool z) {
        linear_lock_mask = axis_mask(x, y, z);
        velocity = project_linear(velocity);
        wake();
        note_mutated();
        return *this;
    }

    Vec3 center_of_mass() const {
        return transform.position + quat_rotate(transform.rotation, local_center);
    }

    Vec3 center_of_mass(const Quat &rot) const {
        return transform.position + quat_rotate(rot, local_center);
    }

    Mat3 world_inverse_inertia_tensor() const {
        if (type != BodyType::Dynamic || inverse_mass <= 0.0f || fixed_rotation)
            return Mat3::zero();
        const Mat3 R = transform.rotation.normalized().to_mat3();
        Mat3 w = R * inverse_inertia * R.transposed();
        if (angular_lock_mask != 0) {
            for (int axis = 0; axis < 3; ++axis) {
                if (angular_lock_mask & (1u << axis)) {
                    for (int k = 0; k < 3; ++k) {
                        w.m[axis][k] = 0.0f;
                        w.m[k][axis] = 0.0f;
                    }
                }
            }
        }
        return w;
    }

    void rotate_by(const Quat &delta_rot) {
        if (local_center.x == 0.0f && local_center.y == 0.0f && local_center.z == 0.0f) {
            transform.rotation = (delta_rot * transform.rotation).normalized();
            return;
        }
        const Vec3 before = quat_rotate(transform.rotation, local_center);
        transform.rotation = (delta_rot * transform.rotation).normalized();
        transform.position += before - quat_rotate(transform.rotation, local_center);
    }

    Body &set_mass_data(const MassData &data) {
        auto_mass = false;
        if (type != BodyType::Dynamic) {
            mass = inverse_mass = 0.0f;
            inertia = inverse_inertia = Mat3::zero();
            local_center = {};
            return *this;
        }
        mass = std::max(data.mass, 0.0f);
        inertia = data.inertia;
        local_center = data.center;
        inverse_mass = mass > 0.0f ? 1.0f / mass : 0.0f;
        inverse_inertia = (mass > 0.0f && !fixed_rotation) ? mat3_inverse(inertia) : Mat3::zero();
        return *this;
    }

    Body &reset_mass_data() {
        if (type != BodyType::Dynamic) {
            mass = inverse_mass = 0.0f;
            inertia = inverse_inertia = Mat3::zero();
            local_center = {};
            return *this;
        }
        MassData total{};
        for (const auto &fixture : fixtures) {
            if (!fixture) continue;
            total = combine(total, transformed(mass_data(fixture->shape, fixture->material.density),
                                               fixture->local));
        }
        auto_mass = true;
        if (total.mass <= 0.0f) {
            mass = inverse_mass = 0.0f;
            inertia = inverse_inertia = Mat3::zero();
            local_center = {};
            return *this;
        }
        set_mass_data(total);
        auto_mass = true;
        return *this;
    }

    void wake() {
        const bool was_sleeping = sleeping;
        sleeping = false;
        sleep_counter = 0;
        if (was_sleeping)
            note_activity();
    }

    void apply_force(const Vec3 &f) {
        wake();
        force += f;
        note_activity();
    }

    void apply_torque(const Vec3 &t) {
        wake();
        torque += t;
        note_activity();
    }

    void apply_force_at_point(const Vec3 &f, const Vec3 &point) {
        wake();
        force += f;
        torque += (point - center_of_mass()).cross(f);
        note_activity();
    }

    void apply_impulse(const Vec3 &impulse) {
        wake();
        if (inverse_mass > 0.0f)
            velocity += project_linear(impulse) * inverse_mass;
        note_activity();
    }

    void apply_impulse_at_point(const Vec3 &impulse, const Vec3 &point) {
        wake();
        if (inverse_mass <= 0.0f)
            return;
        velocity += project_linear(impulse) * inverse_mass;
        const Vec3 r = point - center_of_mass();
        angular_velocity += world_inverse_inertia_tensor() * r.cross(impulse);
        note_activity();
    }

    Body &set_position(Vec3 value) {
        transform.position = value;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_rotation(Quat value) {
        transform.rotation = value.normalized();
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_transform(Transform value) {
        transform = value;
        transform.rotation = transform.rotation.normalized();
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &translate(Vec3 delta) {
        transform.position += delta;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_velocity(Vec3 value) {
        velocity = project_linear(value);
        wake();
        note_activity();
        return *this;
    }

    Body &set_angular_velocity(Vec3 value) {
        angular_velocity = value;
        wake();
        note_activity();
        return *this;
    }

    Body &set_shape(Shape value) {
        shape = std::move(value);
        shape_hash_epoch = ~0u;
        ++geometry_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_type(BodyType value) {
        type = value;
        ++geometry_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_material(const Material &value) {
        material = value;
        ++material_version;
        wake();
        note_mutated();
        return *this;
    }

    Body &set_filter(std::uint32_t group, std::uint32_t mask) {
        collision_group = group;
        collision_mask = mask;
        ++filter_version;
        wake();
        note_mutated();
        return *this;
    }
};

inline Fixture &Fixture::set_shape(Shape value) {
    shape = std::move(value);
    shape_hash_epoch = ~0u;
    ++geometry_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_local(Transform value) {
    local = value;
    ++geometry_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_material(const Material &value) {
    material = value;
    ++material_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_friction(float value) {
    material.friction = value;
    ++material_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_restitution(float value) {
    material.restitution = value;
    ++material_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_density(float value) {
    material.density = value;
    ++material_version;
    if (body) { body->reset_mass_data(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_filter(std::uint32_t group, std::uint32_t mask) {
    collision_group = group;
    collision_mask = mask;
    ++filter_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}
inline Fixture &Fixture::set_trigger(bool value) {
    trigger = value;
    ++filter_version;
    if (body) { body->wake(); body->note_mutated(); }
    return *this;
}

inline Transform fixture_transform(const Fixture &fixture) {
    const auto &t = fixture.body->transform;
    if (fixture.local.position.x == 0.0f && fixture.local.position.y == 0.0f &&
        fixture.local.position.z == 0.0f && fixture.local.rotation.w == 1.0f &&
        fixture.local.rotation.x == 0.0f && fixture.local.rotation.y == 0.0f &&
        fixture.local.rotation.z == 0.0f) {
        return t;
    }
    return compose_transform(t, fixture.local);
}

} // namespace butter::physics3d
