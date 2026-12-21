# Advanced Physics Extensions / 高级物理扩展模块

All extensions are opt-in header-only modules under `include/butter/extensions/` with corresponding CMake interface targets (`butter::vehicle`, `butter::ragdoll`, `butter::rope`).

- **Buoyancy, Wind & Explosions (`butter/extensions/buoyancy/buoyancy.h`)**: `BuoyancyVolume3D` (submerged fraction, buoyancy center torque, flow velocity, drag), `WindField3D`, `AreaGravity3D`, `apply_explosion_3d`.
- **XPBD Ropes (`butter/extensions/rope/rope.h`)**: `Rope2D` and `Rope3D` with stretch & bending compliance, two-way dynamic body attachments, max-tension breaking (`on_break`), `reel(delta)`, world collision, and self-collision.
- **3D Ragdoll (`butter/extensions/ragdoll/ragdoll.h`)**: `Ragdoll3D::create_humanoid`, spherical joints + cone-twist angular limit enforcement, bone self-collision matrix filtering, active ragdoll PD pose blending (`blend_to_pose`), partial kinematic bones, and parent impulse transfer.
- **3D Vehicle (`butter/extensions/vehicle/vehicle.h`)**: `RaycastVehicle3D` supporting both `WheelQueryMode::Raycast` and `WheelQueryMode::ShapeCast`, suspension spring/damper, Ackermann steering, anti-roll bars, Open/LimitedSlip/Locked differential, multi-gear automatic/manual transmission, and lateral tire grip + drift.
- **Custom Constraints (`butter/extensions/constraints/custom_constraint.h`)**: `CustomConstraint2D`/`3D`, `GearConstraint2D`, `ConeTwistConstraint3D`, `MotorConstraint3D`.
