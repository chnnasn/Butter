# Performance & Memory Guide / 性能与内存优化指南

## Architecture Highlights / 架构优化要点

- **SIMD Abstraction (`butter/math/simd/simd.h`)**: Scalar reference path always preserved alongside SSE2 / AVX2 / NEON / WASM128 `Float4` kernels.
- **SoA Buffers (`butter/core/soa.h`)**: `SolverBodies2D` & `SolverBodies3D` for contiguous velocity/position integration.
- **Custom & Zero-Alloc Memory (`butter/core/`)**: `Allocator`, `TrackingAllocator`, `ObjectPool<T>`, `ScratchAllocator`, `FrameAllocator`.
- **Static BVH & Sparse Active Sets**: Static obstacles stay out of dynamic integration and sleep scans; raycasts traverse SAH-binned `StaticBvh2D`/`StaticBvh3D`.
- **Profiler (`butter/core/profiler.h`)**: Opt-in `PhysicsProfiler` records `mean/P50/P95/P99/max` and phase breakdowns (`broadphase`, `narrowphase`, `velocity`, `position`, `ccd`, `cache_hit_rate`) with zero overhead when disabled.
