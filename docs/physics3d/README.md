# Butter 3D Physics Guide / Butter 3D 物理指南

Header / 头文件: `#include <butter/physics3d/butter3d.h>` — CMake target: `butter::physics3d`.

## Key Features / 核心能力

- **Shapes / 形状**: `Sphere`, `Box`, `Capsule`, `Convex`, `Mesh` (triangle BVH), `Heightfield`.
- **Contact Cache & Solver / 接触缓存与求解器**: Open-addressed flat `ContactCache`, register-cached 4-point Box-Box manifold solving, and `sphere_sphere` fast path.
- **Static BVH & Active Sets / 静态 BVH 与活跃集合**: SAH-binned `StaticBvh3D` and sparse `nonstatic_slots_` iteration across contact building, integration, force clearing, and sleep checks.
- **Joints / 关节**: `DistanceJoint`, `SpringJoint`, `BallSocketJoint`, `HingeJoint`, `PrismaticJoint`, `WeldJoint`, `WheelJoint`, all supporting breakable force/torque thresholds (`break_force`, `break_torque`, `World::on_joint_break`).
- **Axis Freezing / 自由度冻结**: Per-axis `lock_translation(x, y, z)` and `angular_lock_mask` / `fixed_rotation`.
