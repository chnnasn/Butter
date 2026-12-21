# Engine Integration Guide (C++, C ABI, C# & TomCat) / 引擎集成指南

## TomCat Engine & General C++ Integration / TomCat 与 C++ 引擎接入

- **Stable Handles**: Use `world.id(body)` (`World::BodyId`) and `core::HandleTable` for generation-checked references; bind ECS entity IDs via `body.user_data`.
- **Thread-Safe Deferred Mutations**: Enqueue creates/destroys/impulses into `tools::DeferredCommandQueue2D`/`3D` during callbacks or gameplay jobs and call `queue.flush(world)` before `world.step(dt)`.
- **External Scheduler**: Wrap TomCat's thread pool with `core::ExternalJobSystem` and bind via `core::make_world_parallel_for(jobs)`.
- **Debug Visualization**: Implement `tools::DebugRenderer2D` or `tools::DebugRenderer3D` and invoke `tools::debug_draw(world, renderer, flags)`.
- **Health & Profiling**: Run `tools::audit_world(world)` in development builds and attach `core::PhysicsProfiler` for live editor frame budgets.

## C ABI & C# Bindings / C ABI 与 C# 绑定

- Build optional C ABI library (`-DBUTTER_BUILD_C_API=ON`, set `-DBUTTER_C_API_SHARED=ON` for `butter_c.dll` / `libbutter_c.so`).
- C header: `include/butter/c_api/butter_c.h` (`butter_world2d_*`, `butter_world3d_*`, raycasts, snapshots, stats).
- C# P/Invoke project: `bindings/csharp/Butter.csproj` & `bindings/csharp/ButterPhysics.cs` (`ButterPhysics.World2D`, `ButterPhysics.World3D`, `SnapshotHandle`).
