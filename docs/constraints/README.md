# Constraints & Breakable Joints / 约束与可破坏关节

## Built-in Joints / 内置关节

- **2D**: `DistanceJoint`, `SpringJoint`, `HingeJoint`, `PrismaticJoint`, `WeldJoint`, `WheelJoint`.
- **3D**: `DistanceJoint`, `SpringJoint`, `BallSocketJoint`, `HingeJoint`, `PrismaticJoint`, `WeldJoint`, `WheelJoint`.

## Breakable Joints / 可破坏关节

Every joint supports `break_force`, `break_torque`, `accumulated_damage`, `damage_threshold`, `last_reaction_force()`, `last_reaction_torque()`, and `World::on_joint_break`.

```cpp
auto &joint = world.add_distance_joint(anchor, load, 2.0f);
joint.break_force = 500.0f;
world.on_joint_break = [](const auto &ev) {
    // Joint exceeded break_force and was automatically destroyed
};
```

## Custom Constraints / 自定义约束接口

See `butter/extensions/constraints/custom_constraint.h` for `CustomConstraint2D`, `CustomConstraint3D`, `GearConstraint2D`, `ConeTwistConstraint3D`, and `MotorConstraint3D`.
