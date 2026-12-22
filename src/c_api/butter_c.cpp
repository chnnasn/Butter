#include "butter/c_api/butter_c.h"
#include "butter/butter.h"
#include "butter/tools/snapshot.h"
#include <new>

struct ButterWorld2DOpaque {
    butter::physics2d::World world;
};

struct ButterWorld3DOpaque {
    butter::physics3d::World world;
};

struct ButterSnapshotOpaque {
    butter::tools::WorldSnapshot snapshot;
};

namespace {

butter::physics2d::BodyType to_2d_type(ButterBodyType t) noexcept {
    switch (t) {
    case BUTTER_BODY_STATIC: return butter::physics2d::BodyType::Static;
    case BUTTER_BODY_KINEMATIC: return butter::physics2d::BodyType::Kinematic;
    default: return butter::physics2d::BodyType::Dynamic;
    }
}

butter::physics3d::BodyType to_3d_type(ButterBodyType t) noexcept {
    switch (t) {
    case BUTTER_BODY_STATIC: return butter::physics3d::BodyType::Static;
    case BUTTER_BODY_KINEMATIC: return butter::physics3d::BodyType::Kinematic;
    default: return butter::physics3d::BodyType::Dynamic;
    }
}

ButterBodyHandle encode_handle(uint32_t index, uint64_t generation) noexcept {
    const uint32_t gen32 = static_cast<uint32_t>(generation);
    if (gen32 == 0u || index == 0xffffffffu)
        return BUTTER_INVALID_BODY_HANDLE;
    return (static_cast<uint64_t>(gen32) << 32) | static_cast<uint64_t>(index);
}

butter::physics2d::Body *resolve_body2d(ButterWorld2DHandle world, ButterBodyHandle handle) noexcept {
    if (!world || handle == BUTTER_INVALID_BODY_HANDLE)
        return nullptr;
    const uint32_t index = static_cast<uint32_t>(handle & 0xffffffffull);
    const uint32_t gen32 = static_cast<uint32_t>(handle >> 32);
    return world->world.body_by_identity_gen32(index, gen32);
}

butter::physics3d::Body *resolve_body3d(ButterWorld3DHandle world, ButterBodyHandle handle) noexcept {
    if (!world || handle == BUTTER_INVALID_BODY_HANDLE)
        return nullptr;
    const uint32_t index = static_cast<uint32_t>(handle & 0xffffffffull);
    const uint32_t gen32 = static_cast<uint32_t>(handle >> 32);
    return world->world.body_by_identity_gen32(index, gen32);
}

} // namespace

extern "C" {

const char *butter_version_string(void) {
    return BUTTER_VERSION_STRING;
}

ButterWorld2DHandle butter_world2d_create(float gravity_x, float gravity_y) {
    auto *h = new (std::nothrow) ButterWorld2DOpaque();
    if (!h)
        return nullptr;
    h->world.mutable_config().gravity = {gravity_x, gravity_y};
    return h;
}

void butter_world2d_destroy(ButterWorld2DHandle world) {
    delete world;
}

void butter_world2d_step(ButterWorld2DHandle world, float dt) {
    if (world)
        world->world.step(dt);
}

ButterBodyHandle butter_world2d_create_box(ButterWorld2DHandle world, ButterBodyType type,
                                           float x, float y, float hx, float hy, float mass) {
    if (!world)
        return BUTTER_INVALID_BODY_HANDLE;
    auto builder = world->world.create_body().at(x, y).box(hx, hy);
    const auto bt = to_2d_type(type);
    if (bt == butter::physics2d::BodyType::Static)
        builder.static_body();
    else if (bt == butter::physics2d::BodyType::Kinematic)
        builder.kinematic();
    else
        builder.dynamic().mass(mass > 0.0f ? mass : 1.0f);
    auto &b = builder.build();
    const auto id = world->world.id(b);
    return encode_handle(id.index, id.generation);
}

ButterBodyHandle butter_world2d_create_circle(ButterWorld2DHandle world, ButterBodyType type,
                                              float x, float y, float radius, float mass) {
    if (!world)
        return BUTTER_INVALID_BODY_HANDLE;
    auto builder = world->world.create_body().at(x, y).circle(radius);
    const auto bt = to_2d_type(type);
    if (bt == butter::physics2d::BodyType::Static)
        builder.static_body();
    else if (bt == butter::physics2d::BodyType::Kinematic)
        builder.kinematic();
    else
        builder.dynamic().mass(mass > 0.0f ? mass : 1.0f);
    auto &b = builder.build();
    const auto id = world->world.id(b);
    return encode_handle(id.index, id.generation);
}

int32_t butter_world2d_is_body_valid(ButterWorld2DHandle world, ButterBodyHandle body_id) {
    return resolve_body2d(world, body_id) != nullptr ? 1 : 0;
}

int32_t butter_world2d_destroy_body(ButterWorld2DHandle world, ButterBodyHandle body_id) {
    auto *b = resolve_body2d(world, body_id);
    if (!b)
        return 0;
    world->world.destroy_body(*b);
    return 1;
}

int32_t butter_world2d_get_position(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 *out_pos) {
    if (!out_pos)
        return 0;
    auto *b = resolve_body2d(world, body_id);
    if (!b)
        return 0;
    out_pos->x = b->transform.position.x;
    out_pos->y = b->transform.position.y;
    return 1;
}

int32_t butter_world2d_set_position(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 pos) {
    auto *b = resolve_body2d(world, body_id);
    if (!b)
        return 0;
    b->set_position({pos.x, pos.y});
    return 1;
}

int32_t butter_world2d_get_velocity(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 *out_vel) {
    if (!out_vel)
        return 0;
    auto *b = resolve_body2d(world, body_id);
    if (!b)
        return 0;
    out_vel->x = b->velocity.x;
    out_vel->y = b->velocity.y;
    return 1;
}

int32_t butter_world2d_set_velocity(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 vel) {
    auto *b = resolve_body2d(world, body_id);
    if (!b)
        return 0;
    b->velocity = {vel.x, vel.y};
    b->wake();
    return 1;
}

ButterRaycastHit2D butter_world2d_raycast(ButterWorld2DHandle world, ButterVec2 origin,
                                          ButterVec2 direction, float max_distance) {
    ButterRaycastHit2D out{};
    if (!world)
        return out;
    auto hit = world->world.raycast({origin.x, origin.y}, {direction.x, direction.y}, max_distance);
    if (hit) {
        out.hit = 1;
        auto *b = world->world.body_at(hit->body_index);
        if (b) {
            const auto id = world->world.id(*b);
            out.body_id = encode_handle(id.index, id.generation);
        } else {
            out.body_id = BUTTER_INVALID_BODY_HANDLE;
        }
        out.point = {hit->point.x, hit->point.y};
        out.normal = {hit->normal.x, hit->normal.y};
        out.distance = hit->distance;
    }
    return out;
}

uint64_t butter_world2d_state_hash(ButterWorld2DHandle world) {
    if (!world)
        return 0;
    return butter::tools::compute_state_hash(world->world);
}

ButterSnapshotHandle butter_world2d_save_snapshot(ButterWorld2DHandle world) {
    if (!world)
        return nullptr;
    auto *snap = new (std::nothrow) ButterSnapshotOpaque();
    if (!snap)
        return nullptr;
    snap->snapshot = butter::tools::save_state(world->world, butter::tools::SnapshotKind::Rollback);
    return snap;
}

int32_t butter_world2d_restore_snapshot(ButterWorld2DHandle world, ButterSnapshotHandle snapshot) {
    if (!world || !snapshot)
        return 0;
    return butter::tools::try_restore_state(world->world, snapshot->snapshot) ? 1 : 0;
}

ButterStepStats butter_world2d_get_stats(ButterWorld2DHandle world) {
    ButterStepStats s{};
    if (!world)
        return s;
    const auto &st = world->world.step_statistics();
    s.body_count = static_cast<uint32_t>(world->world.body_count());
    s.active_body_count = static_cast<uint32_t>(world->world.body_sets().active.size());
    s.contact_count = static_cast<uint32_t>(st.active_constraints);
    s.step_ms = st.detection_ms + st.velocity_ms + st.position_ms + st.ccd_ms;
    s.simulation_time = world->world.simulation_time();
    return s;
}

// -------------------- 3D World API --------------------

ButterWorld3DHandle butter_world3d_create(float gravity_x, float gravity_y, float gravity_z) {
    auto *h = new (std::nothrow) ButterWorld3DOpaque();
    if (!h)
        return nullptr;
    h->world.mutable_config().gravity = {gravity_x, gravity_y, gravity_z};
    return h;
}

void butter_world3d_destroy(ButterWorld3DHandle world) {
    delete world;
}

void butter_world3d_step(ButterWorld3DHandle world, float dt) {
    if (world)
        world->world.step(dt);
}

ButterBodyHandle butter_world3d_create_box(ButterWorld3DHandle world, ButterBodyType type,
                                           float x, float y, float z,
                                           float hx, float hy, float hz, float mass) {
    if (!world)
        return BUTTER_INVALID_BODY_HANDLE;
    auto builder = world->world.create_body().at(x, y, z).box(hx, hy, hz);
    const auto bt = to_3d_type(type);
    if (bt == butter::physics3d::BodyType::Static)
        builder.static_body();
    else if (bt == butter::physics3d::BodyType::Kinematic)
        builder.kinematic();
    else
        builder.dynamic().mass(mass > 0.0f ? mass : 1.0f);
    auto &b = builder.build();
    const auto id = world->world.id(b);
    return encode_handle(id.index, id.generation);
}

ButterBodyHandle butter_world3d_create_sphere(ButterWorld3DHandle world, ButterBodyType type,
                                              float x, float y, float z, float radius, float mass) {
    if (!world)
        return BUTTER_INVALID_BODY_HANDLE;
    auto builder = world->world.create_body().at(x, y, z).sphere(radius);
    const auto bt = to_3d_type(type);
    if (bt == butter::physics3d::BodyType::Static)
        builder.static_body();
    else if (bt == butter::physics3d::BodyType::Kinematic)
        builder.kinematic();
    else
        builder.dynamic().mass(mass > 0.0f ? mass : 1.0f);
    auto &b = builder.build();
    const auto id = world->world.id(b);
    return encode_handle(id.index, id.generation);
}

int32_t butter_world3d_is_body_valid(ButterWorld3DHandle world, ButterBodyHandle body_id) {
    return resolve_body3d(world, body_id) != nullptr ? 1 : 0;
}

int32_t butter_world3d_destroy_body(ButterWorld3DHandle world, ButterBodyHandle body_id) {
    auto *b = resolve_body3d(world, body_id);
    if (!b)
        return 0;
    world->world.destroy_body(*b);
    return 1;
}

int32_t butter_world3d_get_position(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 *out_pos) {
    if (!out_pos)
        return 0;
    auto *b = resolve_body3d(world, body_id);
    if (!b)
        return 0;
    out_pos->x = b->transform.position.x;
    out_pos->y = b->transform.position.y;
    out_pos->z = b->transform.position.z;
    return 1;
}

int32_t butter_world3d_set_position(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 pos) {
    auto *b = resolve_body3d(world, body_id);
    if (!b)
        return 0;
    b->set_position({pos.x, pos.y, pos.z});
    return 1;
}

int32_t butter_world3d_get_velocity(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 *out_vel) {
    if (!out_vel)
        return 0;
    auto *b = resolve_body3d(world, body_id);
    if (!b)
        return 0;
    out_vel->x = b->velocity.x;
    out_vel->y = b->velocity.y;
    out_vel->z = b->velocity.z;
    return 1;
}

int32_t butter_world3d_set_velocity(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 vel) {
    auto *b = resolve_body3d(world, body_id);
    if (!b)
        return 0;
    b->velocity = {vel.x, vel.y, vel.z};
    b->wake();
    return 1;
}

ButterRaycastHit3D butter_world3d_raycast(ButterWorld3DHandle world, ButterVec3 origin,
                                          ButterVec3 direction, float max_distance) {
    ButterRaycastHit3D out{};
    if (!world)
        return out;
    auto hit = world->world.raycast({origin.x, origin.y, origin.z},
                                    {direction.x, direction.y, direction.z}, max_distance);
    if (hit) {
        out.hit = 1;
        auto *b = world->world.body_at(hit->body_index);
        if (b) {
            const auto id = world->world.id(*b);
            out.body_id = encode_handle(id.index, id.generation);
        } else {
            out.body_id = BUTTER_INVALID_BODY_HANDLE;
        }
        out.point = {hit->point.x, hit->point.y, hit->point.z};
        out.normal = {hit->normal.x, hit->normal.y, hit->normal.z};
        out.distance = hit->distance;
    }
    return out;
}

uint64_t butter_world3d_state_hash(ButterWorld3DHandle world) {
    if (!world)
        return 0;
    return butter::tools::compute_state_hash(world->world);
}

ButterSnapshotHandle butter_world3d_save_snapshot(ButterWorld3DHandle world) {
    if (!world)
        return nullptr;
    auto *snap = new (std::nothrow) ButterSnapshotOpaque();
    if (!snap)
        return nullptr;
    snap->snapshot = butter::tools::save_state(world->world, butter::tools::SnapshotKind::Rollback);
    return snap;
}

int32_t butter_world3d_restore_snapshot(ButterWorld3DHandle world, ButterSnapshotHandle snapshot) {
    if (!world || !snapshot)
        return 0;
    return butter::tools::try_restore_state(world->world, snapshot->snapshot) ? 1 : 0;
}

ButterStepStats butter_world3d_get_stats(ButterWorld3DHandle world) {
    ButterStepStats s{};
    if (!world)
        return s;
    const auto &st = world->world.step_statistics();
    s.body_count = static_cast<uint32_t>(world->world.body_count());
    s.active_body_count = static_cast<uint32_t>(world->world.body_sets().active.size());
    s.contact_count = static_cast<uint32_t>(st.active_constraints);
    s.step_ms = st.detection_ms + st.velocity_ms + st.position_ms + st.ccd_ms;
    s.simulation_time = world->world.simulation_time();
    return s;
}

void butter_snapshot_destroy(ButterSnapshotHandle snapshot) {
    delete snapshot;
}

} // extern "C"
