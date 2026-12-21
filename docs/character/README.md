# Character Controllers (2D & 3D) / 角色控制器指南

- **2D**: `butter::physics2d::CharacterController2D` (`butter/physics2d/character.h`)
- **3D**: `butter::physics3d::CharacterController` (`butter/physics3d/character.h`)

## Shared Capabilities / 核心特性

- Fluent builder (`CharacterController::create().at(...).capsule(r, h).step_height(...).max_slope(...).ground_snap(...).build()`).
- Ground detection, slope angle clamping, automatic stair stepping, ground snapping, wall sliding, ceiling clamping.
- **Moving Platform Following**: Tracks `ground_body` displacement/rotation between steps.
- **Penetration Recovery**: Automatically resolves initial overlap before sweeping.
- **Dynamic Body Pushing**: Configurable `push_strength` imparts momentum to dynamic obstacles.
- **Crouch / Resize**: `try_resize(world, new_half_length)` checks overhead clearance before standing up.
- **2D One-Way Platforms**: Predicate `is_one_way(body, fixture)` and `drop_through_one_way` toggle.
- **3D Climbing & Character Pairs**: `climbing` mode and `CharacterController::resolve_character_pair(a, b)`.
