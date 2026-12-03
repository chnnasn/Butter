#pragma once

#include "butter/core/material.h"
#include "butter/physics2d/shapes.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace butter::physics2d {

enum class BodyType { Static, Dynamic, Kinematic };
enum class SolverMode { Impulse, PBD };

struct Body;
// Heap-owned mutation log shared between World and its Bodies so controlled
// setters can record touched slots in O(1) while staying valid across World
// moves. Used when `Config::track_direct_field_writes` is false.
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
    Shape shape{Circle{}};
    Transform local{};
    Material material{};
    float restitution_threshold{1};
    bool trigger{false};
    std::uint32_t collision_group{1}, collision_mask{0xffffffffu};
    std::uint64_t user_data{};
    // Revision counters. Every field the engine has to react to is grouped by
    // what it invalidates: geometry (shape/offset), material, and filtering.
    // The world polls these counters once per step and only does the expensive
    // work for the objects that moved. Direct field writes still work; they
    // bypass the counter and are caught by the exact snapshot comparison, which
    // is the documented cost of the compatibility path.
    std::uint32_t geometry_version{0};
    std::uint32_t material_version{0};
    std::uint32_t filter_version{0};
    // Per-step memo of the content hash. A shape that participates in many
    // contacts is hashed once per step instead of once per contact.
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
    // Index of this body inside its World. Engine-managed; kept current so the
    // solver can map a body back to a slot in O(1) while building islands.
    std::uint32_t slot{0};
    // Stable identity slot, independent of the solver's dense storage index.
    std::uint32_t identity_slot{0};
    MutationLog *mutation_log_{nullptr};
    void note_activity() const {
        if (mutation_log_)
            mutation_log_->mark(std::uint32_t(slot), MutationLog::kActivity);
    }
    void note_mutated() const {
        if (mutation_log_)
            mutation_log_->mark(std::uint32_t(slot), MutationLog::kActivity | MutationLog::kEdit);
    }
    // Revision counters, grouped by what they invalidate. See Fixture for the
    // contract: the controlled setters below bump them, direct writes do not
    // and are picked up by the per-step snapshot comparison instead.
    std::uint32_t transform_version{0};
    std::uint32_t geometry_version{0};
    std::uint32_t material_version{0};
    std::uint32_t filter_version{0};
    mutable std::uint64_t shape_hash_cache{0};
    mutable std::uint32_t shape_hash_epoch{0};
    Vec2 velocity{};
    float angular_velocity{0};
    float mass{1};
    float inverse_mass{1};
    float inertia{1};
    float inverse_inertia{1};
    // Centroid offset in body space. Constraints use the centroid as their
    // lever-arm origin and integration rotates about it, exactly like Box2D's
    // sweep localCenter. Zero for symmetric single-shape bodies.
    Vec2 local_center{};
    float linear_damping{0.02f};
    float angular_damping{0.02f};
    Material material{};
    Shape shape{Circle{}};
    bool trigger{false};
    std::uint32_t collision_group{1}, collision_mask{0xffffffffu};
    bool bullet{false}; // Also sweep against other dynamic bodies.
    bool sleeping{false};
    int sleep_counter{0};
    std::uint64_t user_data{};
    bool use_default_shape{true};
    bool fixed_rotation{false};
    // Fixture-driven mass data is recomputed on every fixture change while
    // this is set. Clear it to keep hand-assigned mass properties.
    bool auto_mass{true};
    Vec2 force{};
    float torque{};
    std::vector<std::unique_ptr<Fixture>> fixtures;
    bool is_dynamic() const { return type == BodyType::Dynamic && inverse_mass > 0 && !sleeping; }
    Vec2 center_of_mass() const {
        return transform.position + rotate(local_center, Rot(transform.angle));
    }
    Vec2 center_of_mass(Rot rotation) const { return transform.position + rotate(local_center, rotation); }
    // Rotate in place about the centroid: the body origin has to compensate so
    // the centroid stays where the physics put it.
    void rotate_by(float delta_angle) {
        if (local_center.x == 0 && local_center.y == 0) {
            transform.angle += delta_angle;
            return;
        }
        const Vec2 before = rotate(local_center, Rot(transform.angle));
        transform.angle += delta_angle;
        transform.position += before - rotate(local_center, Rot(transform.angle));
    }
    // Assign explicit mass properties, bypassing fixture-derived data.
    Body& set_mass_data(const MassData& data) {
        auto_mass = false;
        if (type != BodyType::Dynamic) {
            mass = inverse_mass = inertia = inverse_inertia = 0;
            local_center = {};
            return *this;
        }
        mass = data.mass;
        inertia = data.inertia;
        local_center = data.center;
        inverse_mass = mass > 0 ? 1.0f / mass : 0.0f;
        inverse_inertia = inertia > 0 ? 1.0f / inertia : 0.0f;
        return *this;
    }
    // Recompute mass, centroid and inertia from every fixture's shape, density
    // and local offset. Static/kinematic bodies carry no mass.
    Body& reset_mass_data() {
        if (type != BodyType::Dynamic) {
            mass = inverse_mass = inertia = inverse_inertia = 0;
            local_center = {};
            return *this;
        }
        MassData total{};
        for (const auto& fixture : fixtures)
            total = combine(total, transformed(mass_data(fixture->shape, fixture->material.density),
                                               fixture->local));
        auto_mass = true;
        if (total.mass <= 0) {
            // No mass-bearing geometry: stay dynamic but immovable. Explicit
            // set_mass_data() is required to revive the body.
            mass = inertia = 0;
            inverse_mass = inverse_inertia = 0;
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
    // Controlled mutation paths. They keep the fluent style but also record what
    // changed, so the engine re-derives data only for objects that were actually
    // touched. A controlled edit also wakes the body: a body held still by a
    // joint would otherwise stay asleep and ignore the new value.
    Body &set_position(Vec2 value) {
        transform.position = value;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }
    Body &set_angle(float value) {
        transform.angle = value;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }
    Body &set_transform(Transform value) {
        transform = value;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }
    Body &translate(Vec2 delta) {
        transform.position += delta;
        ++transform_version;
        wake();
        note_mutated();
        return *this;
    }
    Body &set_shape(Shape value) {
        shape = std::move(value);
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
    ++geometry_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_local(Transform value) {
    local = value;
    ++geometry_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_material(const Material &value) {
    material = value;
    ++material_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_friction(float value) {
    material.friction = value;
    ++material_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_restitution(float value) {
    material.restitution = value;
    ++material_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_density(float value) {
    material.density = value;
    ++material_version;
    if (body) {
        body->reset_mass_data();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_filter(std::uint32_t group, std::uint32_t mask) {
    collision_group = group;
    collision_mask = mask;
    ++filter_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}
inline Fixture &Fixture::set_trigger(bool value) {
    trigger = value;
    ++filter_version;
    if (body) {
        body->wake();
        body->note_mutated();
    }
    return *this;
}


inline Transform fixture_transform(const Fixture &fixture, Rot body_rot) {
    const auto &t = fixture.body->transform;
    if (fixture.local.angle == 0)
        return {t.position + rotate(fixture.local.position, body_rot), t.angle};
    return {t.position + rotate(fixture.local.position, body_rot), t.angle + fixture.local.angle};
}

inline Transform fixture_transform(const Fixture &fixture) {
    const auto &t = fixture.body->transform;
    if (fixture.local.position.x == 0 && fixture.local.position.y == 0)
        return {t.position, t.angle + fixture.local.angle};
    return fixture_transform(fixture, Rot(t.angle));
}

} // namespace butter::physics2d
