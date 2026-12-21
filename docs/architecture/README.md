# Butter Architecture Overview / 架构总览

## Module Layout / 模块划分

- `butter/math/` & `butter/math/simd/`: Scalar reference + SSE2/AVX2/NEON/WASM128 `Float4`, AABB/Circle/Sphere batch tests, and velocity integrators.
- `butter/core/`: `Allocator`, `TrackingAllocator`, `ObjectPool`, `ScratchAllocator`, `FrameAllocator`, generational `HandleTable`, `JobSystem` (`SingleThreadJobSystem`, `InternalThreadPool`, `ExternalJobSystem`), `SolverBodies2D`/`3D` SoA buffers, `CollisionMatrix`, `PhysicsProfiler`, and deterministic little-endian `BinaryWriter`/`BinaryReader`/`StateHasher`.
- `butter/physics2d/` & `butter/physics3d/`: Standalone 2D/3D worlds with dual Dynamic Tree + SAH-binned `StaticBvh`, flat open-addressed contact caches, compact 1-point circle solver, adaptive substeps, CCD, character controllers, effectors, tilemap merger, and non-alloc queries.
- `butter/tools/`: `WorldSnapshot` (`Transform`/`Simulation`/`Rollback`), `RollbackBuffer`, `PhysicsRecorder`, `DebugRenderer2D`/`3D`, `audit_world`, and `DeferredCommandQueue`.
- `butter/extensions/`: Opt-in 3D buoyancy/wind/explosion, XPBD 2D/3D ropes, 3D humanoid ragdoll, Raycast/ShapeCast vehicle, and custom constraint interfaces.
- `include/butter/c_api/` & `bindings/csharp/`: Optional compiled C ABI (`butter::c_api`) and C# P/Invoke wrapper.

## Simulation Pipeline / 模拟流水线

1. Flush `DeferredCommandQueue` (optional host hook).
2. Sync external writes & update `BodySets` (`active`, `sleeping`, `kinematic`, `static_bodies`).
3. Broad Phase (`DynamicTree` + `StaticBvh2D`/`StaticBvh3D`) & Narrow Phase (GJK/EPA/SAT/analytical Circle & Sphere).
4. Persistent Contact Cache & Solver Island construction (parallelized via `JobSystem` when configured).
5. Warm Start → Velocity Constraint Solve → CCD / Integration → Position Correction.
6. Breakable joint evaluation → Sleep/Wake propagation → Event dispatch → Statistics / Snapshot / Recording.
