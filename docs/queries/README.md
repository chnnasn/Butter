# Spatial Queries API (2D & 3D) / 空间查询指南

Unified zero-allocation & batch query helpers live in `butter/physics2d/query_ext.h` and `butter/physics3d/query_ext.h`.

| Query / 查询 | 2D | 3D |
|---|---|---|
| `world.raycast` | ✅ | ✅ |
| `raycast_any` | ✅ | ✅ |
| `raycast_all(..., std::span<RaycastHit>)` | ✅ (non-alloc + overflow flag) | ✅ (non-alloc + overflow flag) |
| `circle_cast` / `sphere_cast` | ✅ `circle_cast` | ✅ `sphere_cast` |
| `box_cast` / `capsule_cast` | ✅ | ✅ |
| `overlap_shape_non_alloc` | ✅ | ✅ |
| `world.closest_point` / `distance_query` | ✅ | ✅ |
| `batch_raycast(..., JobSystem*)` | ✅ | ✅ |

Use `butter::core::QueryFilterBuilder` to filter by `layer_mask`, `ignore(&body)`, `include_triggers(false)`, `only_dynamic()`, or `only_static()`.
