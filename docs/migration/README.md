# Migration Guides / 引擎迁移指南

## Box2D 2.4 → Butter 2D

| Box2D 2.4 | Butter 2D |
|---|---|
| `b2World` | `butter::physics2d::World` |
| `b2BodyDef` + `CreateBody` | `world.create_body().dynamic().at(x, y).box(hx, hy).build()` |
| `b2FixtureDef` | `world.create_empty_body()` + `world.add_fixture(body, fixture)` |
| `b2RevoluteJoint` / `b2PrismaticJoint` / `b2WeldJoint` | `world.add_hinge_joint_at` / `add_prismatic_joint_at` / `add_weld_joint_at` |
| `b2RayCastCallback` | `world.raycast(...)`, `raycast_all(..., std::span)` |
| `b2ContactListener::PreSolve` | `world.on_pre_solve = [](PreSolveContact &c) { ... };` |

## Box2D 3.x → Butter 2D

| Box2D 3.x | Butter 2D |
|---|---|
| `b2WorldId` + `b2World_Step` | `physics2d::World` + `world.step(dt)` |
| `b2WorldDef::workerCount` + task callbacks | `core::InternalThreadPool` / `core::ExternalJobSystem` + `config.parallel_for` |
| `b2WorldDef::subStepCount` | `world.mutable_config().substeps = 4; lightweight_substeps = true;` |
| `b2BodyId` | `World::BodyId` (`world.id(body)`, `world.body(id)`) |
| `b2World_CastRay` / `CastCircle` | `world.raycast` / `circle_cast` / `batch_raycast` |

## Jolt Physics → Butter 3D

| Jolt Physics | Butter 3D |
|---|---|
| `JPH::PhysicsSystem` | `butter::physics3d::World` |
| `BodyInterface::CreateAndAddBody` | `world.create_body().dynamic().at(...).box(...).build()` |
| `CharacterVirtual` | `butter::physics3d::CharacterController` |
| `BroadPhaseLayerInterface` / `ObjectLayerPairFilter` | `world.collision_matrix()` + `enable_collision_matrix_filter()` |
| `VehicleConstraint` | `butter::extensions::RaycastVehicle3D` (`Raycast` or `ShapeCast`) |
| `StateRecorderImpl` | `butter::tools::save_state` / `restore_state` / `RollbackBuffer` |

## Unity Physics → Butter Concept Map / Unity 物理概念对照

| Unity Physics | Butter |
|---|---|
| `Rigidbody` / `Rigidbody2D` | `physics3d::Body` / `physics2d::Body` |
| `PhysicsMaterial` (`frictionCombine`, `bounceCombine`) | `butter::Material` (`CombineMode`) |
| `Physics.IgnoreLayerCollision` | `world.collision_matrix().disable(a, b)` |
| `CharacterController` | `CharacterController` (3D) / `CharacterController2D` (2D) |
| `TilemapCollider2D` + `CompositeCollider2D` | `physics2d::TilemapCollider2D` / `CompositeCollider2D` |
| `PlatformEffector2D` / `SurfaceEffector2D` / `AreaEffector2D` / `PointEffector2D` / `BuoyancyEffector2D` | `butter/physics2d/effectors.h` (matching names) |
| `RaycastNonAlloc` / `SphereCast` | `raycast_all(..., std::span)` / `sphere_cast` |
