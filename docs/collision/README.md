# Collision Filtering & Materials / 碰撞过滤与物理材质

## 32-Layer Collision Matrix / 32 层碰撞矩阵

```cpp
world.collision_matrix()
    .disable(PlayerLayer, PlayerLayer)
    .disable(PlayerLayer, FriendlyBulletLayer)
    .enable(PlayerLayer, EnemyLayer)
    .ignore_pair(&bodyA, &bodyB);
world.enable_collision_matrix_filter();
```

## Material Combine Modes / 材质混合模式

`butter::Material` supports `CombineMode::Average`, `Minimum`, `Maximum`, `Multiply`, and `GeometricMean` (default friction = GeometricMean, restitution = Maximum for full backwards compatibility), plus `static_friction`, `rolling_friction`, `surface_velocity`, and `restitution_threshold`.

```cpp
auto ice = butter::Material{}
    .set_friction(0.02f)
    .set_restitution(0.1f)
    .set_friction_combine(butter::CombineMode::Minimum);
```
