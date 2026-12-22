#pragma once

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) || defined(__CYGWIN__)
#if defined(BUTTER_C_API_EXPORTS)
#define BUTTER_C_API __declspec(dllexport)
#elif defined(BUTTER_C_API_SHARED)
#define BUTTER_C_API __declspec(dllimport)
#else
#define BUTTER_C_API
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define BUTTER_C_API __attribute__((visibility("default")))
#else
#define BUTTER_C_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ButterWorld2DOpaque *ButterWorld2DHandle;
typedef struct ButterWorld3DOpaque *ButterWorld3DHandle;
typedef struct ButterSnapshotOpaque *ButterSnapshotHandle;

// Generational body handle encoding: ((uint64_t)generation << 32) | (uint64_t)index.
// Live bodies always carry a non-zero generation; 0 is reserved as an invalid handle.
typedef uint64_t ButterBodyHandle;
#define BUTTER_INVALID_BODY_HANDLE ((ButterBodyHandle)0ULL)

typedef enum ButterBodyType {
    BUTTER_BODY_STATIC = 0,
    BUTTER_BODY_KINEMATIC = 1,
    BUTTER_BODY_DYNAMIC = 2
} ButterBodyType;

typedef struct ButterVec2 {
    float x;
    float y;
} ButterVec2;

typedef struct ButterVec3 {
    float x;
    float y;
    float z;
} ButterVec3;

typedef struct ButterQuat {
    float x;
    float y;
    float z;
    float w;
} ButterQuat;

typedef struct ButterRaycastHit2D {
    int32_t hit;
    uint32_t _padding;
    ButterBodyHandle body_id;
    ButterVec2 point;
    ButterVec2 normal;
    float distance;
} ButterRaycastHit2D;

typedef struct ButterRaycastHit3D {
    int32_t hit;
    uint32_t _padding;
    ButterBodyHandle body_id;
    ButterVec3 point;
    ButterVec3 normal;
    float distance;
} ButterRaycastHit3D;

typedef struct ButterStepStats {
    uint32_t body_count;
    uint32_t active_body_count;
    uint32_t contact_count;
    double step_ms;
    double simulation_time;
} ButterStepStats;

// Library version
BUTTER_C_API const char *butter_version_string(void);

// -------------------- 2D World API --------------------
BUTTER_C_API ButterWorld2DHandle butter_world2d_create(float gravity_x, float gravity_y);
BUTTER_C_API void butter_world2d_destroy(ButterWorld2DHandle world);
BUTTER_C_API void butter_world2d_step(ButterWorld2DHandle world, float dt);
BUTTER_C_API ButterBodyHandle butter_world2d_create_box(ButterWorld2DHandle world, ButterBodyType type,
                                                        float x, float y, float hx, float hy, float mass);
BUTTER_C_API ButterBodyHandle butter_world2d_create_circle(ButterWorld2DHandle world, ButterBodyType type,
                                                           float x, float y, float radius, float mass);
BUTTER_C_API int32_t butter_world2d_is_body_valid(ButterWorld2DHandle world, ButterBodyHandle body_id);
BUTTER_C_API int32_t butter_world2d_destroy_body(ButterWorld2DHandle world, ButterBodyHandle body_id);
BUTTER_C_API int32_t butter_world2d_get_position(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 *out_pos);
BUTTER_C_API int32_t butter_world2d_set_position(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 pos);
BUTTER_C_API int32_t butter_world2d_get_velocity(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 *out_vel);
BUTTER_C_API int32_t butter_world2d_set_velocity(ButterWorld2DHandle world, ButterBodyHandle body_id, ButterVec2 vel);
BUTTER_C_API ButterRaycastHit2D butter_world2d_raycast(ButterWorld2DHandle world, ButterVec2 origin,
                                                       ButterVec2 direction, float max_distance);
BUTTER_C_API uint64_t butter_world2d_state_hash(ButterWorld2DHandle world);
BUTTER_C_API ButterSnapshotHandle butter_world2d_save_snapshot(ButterWorld2DHandle world);
BUTTER_C_API int32_t butter_world2d_restore_snapshot(ButterWorld2DHandle world, ButterSnapshotHandle snapshot);
BUTTER_C_API ButterStepStats butter_world2d_get_stats(ButterWorld2DHandle world);

// -------------------- 3D World API --------------------
BUTTER_C_API ButterWorld3DHandle butter_world3d_create(float gravity_x, float gravity_y, float gravity_z);
BUTTER_C_API void butter_world3d_destroy(ButterWorld3DHandle world);
BUTTER_C_API void butter_world3d_step(ButterWorld3DHandle world, float dt);
BUTTER_C_API ButterBodyHandle butter_world3d_create_box(ButterWorld3DHandle world, ButterBodyType type,
                                                        float x, float y, float z,
                                                        float hx, float hy, float hz, float mass);
BUTTER_C_API ButterBodyHandle butter_world3d_create_sphere(ButterWorld3DHandle world, ButterBodyType type,
                                                           float x, float y, float z, float radius, float mass);
BUTTER_C_API int32_t butter_world3d_is_body_valid(ButterWorld3DHandle world, ButterBodyHandle body_id);
BUTTER_C_API int32_t butter_world3d_destroy_body(ButterWorld3DHandle world, ButterBodyHandle body_id);
BUTTER_C_API int32_t butter_world3d_get_position(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 *out_pos);
BUTTER_C_API int32_t butter_world3d_set_position(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 pos);
BUTTER_C_API int32_t butter_world3d_get_velocity(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 *out_vel);
BUTTER_C_API int32_t butter_world3d_set_velocity(ButterWorld3DHandle world, ButterBodyHandle body_id, ButterVec3 vel);
BUTTER_C_API ButterRaycastHit3D butter_world3d_raycast(ButterWorld3DHandle world, ButterVec3 origin,
                                                       ButterVec3 direction, float max_distance);
BUTTER_C_API uint64_t butter_world3d_state_hash(ButterWorld3DHandle world);
BUTTER_C_API ButterSnapshotHandle butter_world3d_save_snapshot(ButterWorld3DHandle world);
BUTTER_C_API int32_t butter_world3d_restore_snapshot(ButterWorld3DHandle world, ButterSnapshotHandle snapshot);
BUTTER_C_API ButterStepStats butter_world3d_get_stats(ButterWorld3DHandle world);

// -------------------- Snapshot Lifetime --------------------
BUTTER_C_API void butter_snapshot_destroy(ButterSnapshotHandle snapshot);

#ifdef __cplusplus
}
#endif
