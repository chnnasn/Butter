# Butter

> **Butter** - Make Physics Smooth Again!
> A modern, fluent, intuitive C++20 header-only physics engine.

[中文](README.zh-CN.md)

## Introduction

Butter aims for a C#/TypeScript-like fluent API while keeping C++ performance and zero-overhead abstraction.

The quick start uses `butter::physics3d`. A 2D project can include `butter::physics2d` independently. See the [2D and 3D benchmarks](#2d-and-3d-benchmarks) for measured performance and accuracy.

## Quick Start

```cpp
#include <butter/butter.h>
#include <iostream>

using namespace butter::physics3d;

int main() {
    World world;

    world.create_body()
        .static_body()
        .at(0, 0, 0)
        .box(50, 0.5f, 50)
        .friction(0.8f)
        .build();

    auto& ball = world.create_body()
        .dynamic()
        .at(0, 10, 0)
        .sphere(0.5f)
        .bounciness(0.7f)
        .build();

    for (int i = 0; i < 120; ++i) {
        world.step(1.0f / 60.0f);
        std::cout << ball.transform.position.y << "\n";
    }
}
```

## 2D and 3D benchmarks

[Latest paired results](docs/benchmarks/2026-12-21/focus/README.md) cover all 20 workloads and measure the cost of checking direct 2D field edits. See the [previous dynamic tree and solver results](docs/benchmarks/2026-12-21/dual/README.md) for comparison. The figures below predate both rounds.

Butter was measured on 2026-12-21 on Windows x64 with an Intel Core i7-14650HX and MSVC 19.50 Release. Both benchmarks ran serially on logical processor 2. Values are the median of three P95s in microseconds, lower is faster. A query sample times the whole ray batch. Other samples time one physics step. The references are Box2D 3.2.0 for 2D and Jolt 5.7.0 for 3D.

| Dimension | Workload | Butter P95 (µs) | Reference P95 (µs) |
|---|---|---:|---:|
| 2D | 100 identical rays through a row of boxes | 13.1 | 18.2 |
| 2D | 100 rays across a grid, varying origins and angles | 27.9 | 18.0 |
| 2D | 1,000 bullets at 100 m/s | 722.9 | 2225.5 |
| 3D | 256 closest-hit rays | 30.5 | 46.6 |
| 3D | 32 spheres relaunched at 240 m/s each frame | 17.0 | 26.2 |

### 2D · Box2D 3.2.0

Butter (eight velocity iterations, one substep) and Box2D (one worker, four native substeps) passed all 12 checks. The 200 boxes form ten separate staggered columns. With natural sleep, Butter recorded 200 awake body-steps and Box2D recorded 7,000 after warmup. The hanging hinge chain also settles during warmup in Butter. See the [forced-awake timings and solver limits](docs/benchmarks/2026-12-21/README.md#2d-直接求解). In a separate [paired test](docs/benchmarks/2026-12-21/README.md#2d-单点接触与射线查询), Butter was faster on repeated rays. Box2D was faster on varied grid rays and the dense circle pile. The fast scene includes flight, one impact and settling. Its three-round P95 ranking reversed in the 24-round paired test, where Butter measured 635.65 µs and Box2D measured 390.50 µs. With one substep Box2D passed 4 of 12 checks. See the [supplemental results](docs/benchmarks/2026-12-21/summary-single.csv).

![P95 time across 12 2D workloads on a log scale, with values for Butter and Box2D](docs/benchmarks/2026-12-21/2d-p95.svg)

### 3D · Jolt 5.7.0

Butter passed all eight geometry checks. Its maximum bullet position error was 0.50 mm, and every ray hit the expected body with zero distance error. Jolt passed five checks. Asterisks mark `stack`, `mass_ratio` and `obstacles`, where its maximum centre displacement exceeded the 0.20 m limit.

![P95 time across eight 3D workloads. Asterisks flag results exceeding the geometric error limit.](docs/benchmarks/2026-12-21/3d-p95.svg)

[Retest and before/after measurements](docs/benchmarks/2026-12-21/README.md) · [Summary CSV](docs/benchmarks/2026-12-21/summary.csv) · [Raw runs and build fingerprints](docs/benchmarks/2026-12-21) · [Reproduce the timings and charts](examples/README.md#reproduce-the-measurements-and-charts) · [Earlier 2D validation](docs/optimization-20261016.md) · [3D scene and error definitions](docs/bench-3d-jolt.md)

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

## Tests

Tests use lightweight assertions and do not depend on third-party frameworks.

| Test | Coverage |
| --- | --- |
| `test_math` | Vectors, matrices, quaternions, AABB |
| `test_body` | Builder, mass, impulse, colliders |
| `test_collision` | Sphere-sphere, sphere-box, box-box, separation |
| `test_world` | Gravity, raycast, resting ball |
| `test_features` | Impulse-at-point, collision filtering, damping |
| `test_position_solver` | Gravity, contact projection, friction and stacks |
| `test_triggers` | Trigger enter/exit, direction and destruction cleanup |
| `test_shapes` | Capsule, convex and indexed-triangle narrow phase |
| `test_broadphase` | Dynamic-tree broadphase, AABB query and large proxies |
| `test_2d` | 2D bodies, collisions, queries and constraints |
| `test_2d_ccd` | Thin walls, angular/offset sweeps, compound position corrections, 4–64 vertex polygons and failure isolation |
| `test_2d_engine` | Explicit fixtures, engine integration and contact lifecycle |
| `test_3d_motion` | Translation locks, character motion, fixture filters and materials, sparse queries with 10,000 static bodies |
| `test_3d_namespace` | Standalone public 3D header |
| `test_2d_stability` | Large landings, long resting stacks and connected wake/sleep |
| `test_2d_tomcat_stack` | Original TomCat box parameters, time advancement and floor checks |
| `test_2d_tomcat_circles` | 1,000-circle TomCat regression (runs `test_2d_tomcat_stack 1000 circles`) |
| `test_2d_optimization` | Broadphase oracle, cache invalidation, sleeping-world fast path, kinematic motion, solver islands and vertex/CCD buffers |
| `test_2d_mass` | Analytic circle/box/polygon mass, centroid and inertia, fixture transforms |
| `test_2d_broadphase` | Dynamic-tree proxy moves, removals, AABB queries, ray casts and recompute validation |
| `test_2d_joints` | Revolute anchors, lever arms, load, motor torque cap, angular limits and distance regression |
| `test_2d_capsule` | Capsule as exact geometry: discrete test, ray query, sweep and CCD agree on one shape |
| `test_2d_contact_refresh` | Contacts maintained across the second detection pass instead of rebuilt |
| `test_2d_obstacles` | Position-correction safety over a pile plus thousands of static obstacles |
| `test_2d_substeps` | `Config::substeps` buys stacking accuracy and costs nothing when off |
| `test_2d_solver_options` | Position relaxation, interleaved joints and over-correction guards |
| `test_2d_lifetime` | Destroying a body disturbs only its own contacts, joints and slots |
| `test_2d_runtime` | Batched queries, synchronization, CCD bounds and cache/SIMD/parallel equivalence |
| `test_2d_mesh` | Mesh index cost, boundary-surface contacts, seam normals and two-point manifolds |
| `test_2d_adaptive`, `test_2d_callbacks_queries`, `test_2d_extra_joints`, `test_2d_chain_and_presets` | Adaptive substeps, query callbacks, extra joints, chains and presets |
| `test_3d_engine`, `test_3d_stability`, `test_3d_ccd`, `test_3d_mesh`, `test_3d_joints`, `test_3d_lifetime`, `test_3d_runtime`, `test_3d_solver`, `test_3d_geometry` | Engine integration, stability, CCD, meshes, joints, lifetime, runtime, solver and geometry |

Release passed **42/42** in a single run. Debug passed **42/42** across two builds. Two solver tests failed to launch in the Ninja build and passed separately after rebuilding with the Visual Studio generator.

## 3D API

Use `butter::physics3d::World` with either `<butter/physics3d/butter3d.h>` or the umbrella header `<butter/butter.h>`. Both expose the same engine. Link the header-only CMake target `butter::physics3d`. The legacy `butter::World` and its collider hierarchy have been removed.

Use `body.transform.position` and `body.transform.rotation` for the pose. Inspect the default shape through `body.shape` or attach multiple shapes using `World::create_empty_body` and `World::add_fixture`. Configure gravity and the fixed time step through `World::Config`. Collision impulses are reported through `on_post_solve`, and `on_trigger` reports overlap transitions. The broadphase uses a dynamic AABB tree. Triangle meshes have a local BVH.

```cpp
using namespace butter::physics3d;
World world(World::Config::game_default());
world.on_trigger = [](Body& a, Body& b, bool entering) { /* handle transition */ };
world.create_body().static_body().sphere(3.0f).trigger().build();
```

### Translation locks and character motion

`lock_translation(x, y, z)` locks the selected world axes of the center of mass. This slider can translate along X and still rotate. Call the method again to change locks at runtime. Explicit teleports with `set_position` remain possible. Contact islands with translation locks use the scalar solver.

```cpp
using namespace butter::physics3d;
World world(World::Config::game_default());
auto &slider = world.create_body().at(0, 2, 0).box(.5f, .5f, .5f)
                    .lock_translation(false, true, true).build();
slider.apply_impulse({1, 0, 0});

CharacterController player;
player.position = {3, 2, 0};
auto result = player.move(world, {0.05f, -0.02f, 0});
world.step(1.0f / 60);
```

`CharacterController` sweeps a virtual Y-up capsule from a non-penetrating center. Supply displacement per step, integrating gravity, jumps and velocity in the caller. The result reports actual displacement, ground normal, grounding, ceiling, side and stair contacts. Adjust `step_height`, `ground_snap` and `max_slope_radians`. Sweeps skip triggers and accept an optional body to ignore and a query filter. Initial deep overlap recovery, riding moving platforms and pushing dynamic bodies are outside this controller's scope.

With `track_direct_field_writes` disabled, including `game_default()`, edit static geometry through setters such as `set_position` and `set_shape`. Broadphase sync can then check only nonstatic bodies and logged static edits. The default configuration still detects direct field writes. This optimization covers broadphase sync only. Structural changes can require a full scan.

The 3D CTest targets cover stability, CCD, meshes, joints, lifetime, runtime, geometry and solver behavior. See the [Jolt comparison](docs/bench-3d-jolt.md) for benchmark reproduction and per-scene results.

## 2D module

The 2D API lives beside the 3D API under `butter::physics2d`, so it can be
adopted without changing existing 3D code:

```cpp
#include <butter/physics2d/butter2d.h>
using namespace butter::physics2d;

World world;
world.create_body().static_body().at(0, -1).box(20, 1).build();
auto& ball = world.create_body().dynamic().at(0, 5).circle(0.5f).build();
for (int i = 0; i < 120; ++i) world.step();
```

The 2D module includes circle, box, capsule, convex polygon and indexed
triangle mesh narrow phase, a dynamic AABB-tree broadphase, PBD/impulse
projection, friction, angular motion, sleeping, collision filtering, enter/exit
triggers, raycast/AABB queries, distance and revolute constraints and a
`physics2d_playground` example. `bench_2d [count] [circles|boxes] [awake] [staggered]`
checks landing correctness and reports active and sleeping costs separately; `awake`
explicitly keeps bodies active for comparisons, and `staggered` drops each body from
its own height so an independent CCD timeline per island is actually exercised. The 2D
module now includes conservative swept CCD for circles, boxes, capsules and convex
polygons; meshes are still discrete, because conservative advancement needs a closed
form support function that a non-convex triangle set does not have. The mesh itself
carries an internal BVH, described under "2D mesh acceleration and surface" below.

### Engine integration with explicit fixtures

`World::create_empty_body()` creates a dynamic body without the builder's default
shape. Use `add_fixture(body, definition)` for stable, independently removable
fixtures with local transforms, materials, trigger flags, and category/mask bits.
Do not add explicit fixtures to a builder-created single-shape body.

`contact_filter` adds an optional per-fixture filter. `on_contact(a, b, enter)`
reports transitions between explicit fixtures, including solid contacts and
triggers. Sleeping bodies retain contacts; fixture/body destruction emits exits
before releasing fixtures. Callbacks run with `locked() == true`: queue world
mutations until the callback or `step()` returns. Existing builder bodies retain
the `on_trigger` API. Mixed builder/explicit pairs participate in collision solving,
but do not publish transition callbacks.

`destroy_fixture`, `destroy_joint`, and `destroy_body` release individual objects;
body destruction also removes connected joints. `Body::user_data` and
`Fixture::user_data` are explicit 64-bit values. Engines may use `force`, `torque`,
`fixed_rotation`, and `BodyType::Kinematic`; engines that edit mass/type directly
must keep inverse mass/inertia consistent. Fixture density is metadata: mass and
inertia for explicit compound bodies are supplied by the engine integration.

Distance joints support rotated local anchors and `collide_connected`; soft
joints use `spring_stiffness` and `damping`. Hinges are true revolute
constraints: `add_hinge_joint(a, b, anchor_a, anchor_b)` takes per-body local
anchors and `add_hinge_joint_at(a, b, world_point)` pins both bodies to one
shared world point. A hinge exposes `motor(speed, max_torque)` and
`limit(lower, upper)` (or `no_limit()`); motor and limit impulses are
warm-started, and are dropped when the feature is switched off so a disabled
motor cannot keep pulling. Deep penetration correction is bounded by
`Config::max_position_correction`. Ray queries test circles and convex polygons
(including rotated boxes) rather than their AABBs, and ignore origins inside them.
See the 2D CCD section below for supported shapes and remaining boundaries.

### 2D broadphase and solver islands

The 2D world uses a dynamic AABB tree rather than a uniform grid. Proxies carry
a fat AABB, so a body only reinserts once it moves past the margin; the same
tree backs ray casts and AABB queries. `Config::broadphase_fat_margin` overrides
the margin (a negative value keeps the automatic one derived from the CCD
tolerance), and `world.broadphase_candidate_count()` reports the pairs the last
pass emitted.

Contacts and joints are then grouped into solver islands, built only from awake
dynamic bodies. A shared static floor is deliberately not allowed to merge two
piles, so disjoint piles stay separate and an island with nothing awake is
skipped outright. Since two islands share no body, solving them one after
another is equivalent to a single global Gauss-Seidel sweep, which makes the
grouping a pure performance change. `world.step_statistics().solver_islands`
reports the count for the last step.

### 2D mesh acceleration and surface

A 2D `Mesh` carries its own BVH over its triangles, built from them and invalidated
whenever the vertices change. A query descends the index instead of walking every
triangle, so the triangle count stops appearing in the per-step cost: a mesh of 80
triangles costs 22.24 triangle tests per step and one of 3,200 costs 24.03, a 40x
triangle count for 1.08x work. The mesh's world bounds are read off the index
rather than re-derived from every triangle, and `mesh_triangle_tests()` reports the
running count so the property can be asserted rather than assumed.

A mesh's *surface* is its boundary. The cut between two adjacent triangles is
inside the material and can never generate a contact, so a body that ends up
inside a terrain is ejected through the nearest surface edge and not through a cut.
That edge carries its own outward normal: for a body that has gone past the edge,
the direction from the edge to the body's centre points inward, and following it
would drive the body further into the floor. A mesh contact also gets a real
two-point manifold, so a box resting on a mesh floor is supported across the face
it touches instead of at the single fallback point.

A seam is not a feature. A box sliding across a hundred-triangle mesh floor
crosses ninety-nine seams and ends at exactly the same place as it does across a
single quad (`x=8.06117, y=0.5` for both), because coplanar boundary edges are
merged before the contact is built.

### 2D continuous collision detection (CCD)

2D worlds enable CCD by default for dynamic bodies against static and kinematic
bodies. Set `body.bullet = true` (or `.bullet()` on a builder) to additionally
sweep dynamic/dynamic pairs when either body is a bullet. `config.ccd.enabled =
false` restores discrete stepping. The 3D solver is unchanged.

CCD uses swept bounds and separating-plane conservative advancement for circles,
boxes, capsules and convex polygons. Both bodies' translation and unwrapped
angular travel are included, including rotating local fixture offsets. It advances
to the earliest time of impact, applies restitution/friction impulses, then sweeps
the remaining time again. Forces and damping are integrated once per outer step.
Fixture masks, the custom contact filter, and non-colliding connected joints are
respected. Explicit fixtures emit contact transitions for CCD impacts, including
an enter/exit pair for a bounce that separates within the same step.

`config.ccd.max_impacts` (default 32) bounds impacts **per moving body**;
`max_iterations` (64) and `tolerance` (0.0001 world units) bound conservative
advancement. Contacts at the same TOI are processed together. Budget exhaustion,
nonconvergence, or repeated zero-time hits conservatively clamp only the involved
motions for the rest of the step; unrelated bodies continue through CCD.
`world.ccd_statistics()` separates these failure reasons and records body/collider
indices plus elapsed/local remaining time. `remaining_time` now means the largest
locally clamped interval, not discarded world time. Monitor these diagnostics:
a local clamp is a conservative fallback, not equivalent-quality free motion.

Persistent contacts use clipped two-point polygon manifolds, feature/anchor
matching, accumulated normal/friction impulses, and warm starting. Velocity and
position solving are separate. Contact/joint position corrections are checked
against static and kinematic obstacles, including thin walls absent from the
original contact candidates. Connected dynamic bodies wake and sleep together;
a shared static floor does not join otherwise independent groups.

Meshes still use discrete collision detection: conservative advancement needs a
support function in closed form, which a non-convex triangle soup does not have.
Sensors retain endpoint overlap semantics and do not block CCD motion. Authored
teleports are not swept, and initial penetrations require discrete recovery.
Polygons must be convex and nondegenerate, and rotations are unwrapped (a full
turn is `2*pi`, not zero). Position guards cover the same convex shapes as CCD.

CCD is scheduled per swept island rather than per scene. Movers are partitioned by
whether one of them can actually change the other's path through an impulse, so a
lone bullet or a moving platform no longer forces every unrelated mover onto one
shared timeline. Each island is then advanced to its own end of step inside a
single call, which keeps the stationary index built once instead of once per
island. Bullets and kinematic bodies
remain coupled to everything they can reach; the partition only stops coupling the
things they cannot.

See [TomCat zero-time CCD follow-up](docs/ccd-zero-time-followup.md) for the original
fixture-based stack reproduction and independent static-environment timelines.

See [2D correctness and validation](docs/physics2d-correctness.md) for first-error
reproductions, diagnostic callbacks, stress-test commands, timing boundaries,
and remaining limitations. Historical speed ratios are not a comparison target:
verify physical time, penetration, sleep, and matching activity first.

`test_2d_ccd` includes a tunneling negative control, thin-wall circle/box/polygon
impacts, moving kinematics, bullet pairs, angular/offset sweeps, multiple rebounds,
filters, sleeping bodies, contact transitions, budget fallback, and a deterministic
dense-time collision oracle. Its checks stay enabled in Release builds.

## Examples

```bash
cmake -S . -B build -DBUTTER_BUILD_EXAMPLES=ON
cmake --build build
./build/examples/hello_butter
./build/examples/falling_boxes
./build/examples/chain
./build/examples/playground
```

The GLFW-based exploding crate stack has its own documentation:
[examples/README.md](examples/README.md).

```bash
cmake -S . -B build -DBUTTER_GLFW_DIR=E:/Github/glfw
cmake --build build --target exploding_crates
./build/examples/exploding_crates
```

On Windows, `E:/Github/glfw` is auto-detected when present; otherwise pass
`-DBUTTER_GLFW_DIR=<your GLFW source path>`. GLFW is linked as an external
dependency and is never vendored into Butter.

## Roadmap

### Done

- C++20 header-only core
- Math, rigid body, builder, world, events
- Sphere, box, capsule collision; box-box SAT
- Impulse solver, friction, position correction
- Contact angular velocity so spinning bodies are slowed by friction
- Collision filtering, linear/angular damping, sleeping
- Dynamic AABB-tree broadphase, trigger enter/exit state
- Capsule, convex (GJK/EPA) and indexed triangle mesh narrow-phase collision
- Explosion + dynamic fracture demo
- 2D convex CCD, persistent contact manifolds, warm starting and connected sleeping
- Original TomCat circle/box regressions and activity-aware timing diagnostics
- Cached velocity geometry, small CCD vertex buffers and sleeping-world fast path
- Conservative position-correction prefilter covering compound fixture offsets
- Analytic 2D mass/centroid/inertia recomputation on shape, fixture and density changes
- Rot-cached contact geometry, structure-of-arrays contact points and a flat open-addressing contact cache
- 2D uniform grid replaced by a dynamic AABB tree that also backs ray casts and AABB queries
- 2D hinges upgraded to true revolute constraints with motor, angular limits and warm-started impulses
- Awake-dynamic solver islands with on-demand CCD geometry, and 2D Box2D-style solve ordering
- Versioned shape/material/filter derivations with dirty registration, so each body's derived data is rebuilt once per step
- Persistent contact maintenance: a contact survives its geometry refresh and only its solve parameters are updated
- Static/kinematic obstacle index so a position correction only tests local candidates
- Measured solver-arrangement comparison (sub-steps vs iterations, position relaxation, `interleave_joints`) in `bench_2d_solver_quality`
- 2D capsules swept by CCD; mesh BVH with boundary-surface contacts, seam-merged normals and real two-point manifolds
- CCD scheduled per swept island, so a lone bullet or moving platform no longer couples unrelated movers onto one timeline
- Generation-based body handles with local contact/constraint cleanup on destroy, and movable slot reuse

### Near-term

- Extend CCD coverage for 2D meshes
- Better stacking stability and contact quality
- Reduce dense-contact detection and cache overhead with matched-activity benchmarks
- Preserve thin-wall CCD and long-term stability while optimizing serial work
- Expand joint stability coverage at extreme mass ratios

### Mid-term

- Improve scaling of the parallel solver
- Basic soft body, cloth, spring bones
- Vehicle and character controllers

### Long-term

- Fluids and particles
- Soft-body FEM
- Visual debugger and editor

## Documentation & V1.0 Modules

- [Quickstart](docs/quickstart/README.md) · [Architecture](docs/architecture/README.md) · [2D Physics](docs/physics2d/README.md) · [3D Physics](docs/physics3d/README.md)
- [Character Controllers](docs/character/README.md) · [Collision & Materials](docs/collision/README.md) · [Constraints & Breakable Joints](docs/constraints/README.md) · [Spatial Queries](docs/queries/README.md)
- [Performance & Memory](docs/performance/README.md) · [Multithreading](docs/multithreading/README.md) · [Snapshots & Determinism](docs/determinism/README.md) · [Extensions (Buoyancy/Rope/Ragdoll/Vehicle)](docs/extensions/README.md)
- [Engine Integration (C++/C ABI/C#/TomCat)](docs/integration/README.md) · [Migration Guides (Box2D/Jolt/Unity)](docs/migration/README.md) · [Examples](examples/README.md)

## License

This project is licensed under the [MIT License](LICENSE).
