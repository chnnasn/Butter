# Butter 2D Physics Guide / Butter 2D 物理指南

Header / 头文件: `#include <butter/physics2d/butter2d.h>` — CMake target: `butter::physics2d`.

## Key Features / 核心能力

- **Shapes / 形状**: `Circle`, `Box`, `Capsule`, `Polygon`, `Mesh`, `Chain` (`Mesh::from_chain`).
- **Dense Circle Fast Path / 密集圆形专项求解**: Contiguous L1-resident 1-point solver (`solve_compact_island_1pt`) + fast inline Circle/Box tag classification avoiding per-step FNV-1a hashing.
- **Static BVH & Active Body Sets / 静态空间索引与活跃刚体集合**: SAH-binned `StaticBvh2D` for raycasts and sparse `nonstatic_slots_` skipping static bodies during integration and sleep updates.
- **CCD Modes / 连续碰撞检测模式**: `CCDMode::Disabled`, `Discrete`, `Speculative`, `BulletsOnly`, `Continuous`, `Adaptive` with analytical separated box-box slab sweeps.
- **2D Game Systems / 2D 游戏特性**:
  - `TilemapCollider2D` & `CompositeCollider2D` (greedy maximal rectangle merger eliminating internal seam snags).
  - `CharacterController2D` (slopes, steps, moving platforms, one-way platforms, crouch resize, penetration recovery, dynamic pushing).
  - Effectors: `PlatformEffector2D`, `SurfaceEffector2D`, `AreaEffector2D`, `PointEffector2D`, `BuoyancyEffector2D`.
