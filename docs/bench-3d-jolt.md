# Butter 3D and Jolt baseline

The opt-in target `bench_3d_compare` runs eight identical scene descriptions through the public Butter 3D and Jolt APIs. [Jolt 5.7.0](https://github.com/jrouwe/JoltPhysics/releases/tag/v5.7.0) is pinned to commit `cf16769bb0ede9c45d57d06068ff0689e9702f5c`. CMake verifies the normalized source fingerprint for an offline checkout as well as a download.

```sh
cmake -S . -B build/compare3d -DBUTTER_BUILD_BENCHMARKS=ON -DBUTTER_COMPARE_JOLT=ON
cmake --build build/compare3d --config Release --target bench_3d_compare
build/compare3d/benchmarks/Release/bench_3d_compare > baseline.csv
```

For offline builds add `-DBUTTER_JOLT_SOURCE_DIR=/path/to/JoltPhysics` to the configure command. With a single-configuration generator set `-DCMAKE_BUILD_TYPE=Release` and use the executable in `build/compare3d/benchmarks`.

## Measurement

Each engine runs twice in alternating order (Butter, Jolt, Jolt, Butter) on a single thread. Each trial starts with a fresh world and runs 15 warmup frames followed by 180 measured frames at 60 Hz. Both engines use eight velocity iterations, three position iterations, zero damping, zero restitution and a coefficient of friction of 0.5. Their native sleep and stabilization algorithms remain enabled. Butter uses the game preset with the stated iteration overrides. Jolt uses discrete motion except for the bullets, a single-thread job system and a preallocated 16 MiB temporary arena.

The CSV reports nearest-rank P50, P95 and P99 in microseconds and total heap allocation calls for the 360 measured frames. Allocation hooks cover ordinary and over-aligned C++ allocations and both Jolt allocator hooks. Initial world, pool and acceleration-structure allocation is outside the measurement. These counts quantify incremental heap traffic. Each simulation timer covers one engine step. In the query scene it covers one batch of 256 closest-hit rays with identity/distance checks. Bullet relaunch and the simulation geometry checks run outside the timer.

The gate uses the worst geometric error across both trials, including warmup. A rejected row makes the program exit with code 1 after printing all 16 rows. Compare times alongside errors; different solution accuracy affects the amount of work.

| Scene | Work and geometric check | Gate (m) |
|---|---|---:|
| stack | 20 one-metre cubes. Maximum distance of any centre from its initial stacked position | 0.20 |
| mass_ratio | Six cubes with a 50 kg top cube over 1 kg supports. Same centre error | 0.20 |
| chain | 24 ball-and-socket links, initially hanging with a lateral tip impulse represented by a 2 m/s tip velocity. Largest gap between paired world anchors | 0.05 |
| fast | 32 radius-0.2 m spheres, relaunched every frame at 240 m/s against a 0.1 m wall. Absolute final x error from first contact at 1.75 m | 0.05 |
| obstacles | Same 20-box stack with 256 additional static obstacles in a regular grid. Same centre error | 0.20 |
| queries | Ray above each of 256 separated boxes. Correct closest body and 1.5 m distance on every ray | 0.001 |
| free | 256 freely translating bodies. Distance from the exact constant-velocity trajectory | 0.001 |
| spheres | Two layers of 64 spheres falling onto a plane. Maximum floor penetration and excess height above the resting layers after one second | 0.05 |

## Current README measurements

The 2026-12-21 README figures use three fresh runs. The median run-level P95 for 256 closest-hit rays was 30.5 µs for Butter and 46.6 µs for Jolt 5.7.0. For 32 high-speed spheres it was 17.0 µs and 26.2 µs, respectively. Butter passed all eight geometric checks. Jolt exceeded the 0.20 m center displacement gate in `stack`, `mass_ratio` and `obstacles`. [Chart](benchmarks/2026-12-21/3d-p95.svg) · [Raw runs and metadata](benchmarks/2026-12-21)

The [2026-12-05 archive](benchmarks/2026-12-05) used Box2D 2.4.1 and Jolt 5.0.0. Both the reference code and the 2D solver controls changed between runs.

## Earlier five-run optimization comparison with Jolt 5.0.0

Five paired runs used Windows x64, an Intel Core i7-14650HX and MSVC 19.50.35724.0 Release. Both executables were pinned to logical processor 2. Each pair ran the full benchmark before and after the optimization, alternating which executable went first. The Butter headers and benchmark driver had SHA-256 fingerprints `a7bb4dd7655d3c79ce34f6675033c8176d811c9c00becfbe5bb6b82d10999b3f` (before) and `12d9b0087b625b22242ce5fe794fb1473c142c887400528a4ca5b4f3ae62a5d9` (after). Both executables used the same Jolt revision and benchmark driver.

Each timing column gives the median of five run-level P95s in microseconds. The Jolt column uses the runs paired with optimized Butter. Relative speed is Jolt P95 divided by Butter P95, with Jolt at 100%.

| Scene | Butter before | Butter after (range) | Jolt (range) | Butter relative speed |
|---|---:|---:|---:|---:|
| 256 closest-hit queries | 112.7 | 30.8 (27.0–34.6) | 46.7 (38.2–54.9) | 152% |
| 32 high-speed spheres | 58.8 | 15.5 (15.4–17.5) | 27.6 (26.2–30.1) | 178% |

Optimized Butter had a lower P95 than Jolt in all five runs of each target scene. The ray batches returned the expected body and distance for every query. The maximum bullet position error was 0.000500 m. Both scenes had zero measured Butter allocations. Outside the target scenes, Butter's free-motion P95 increased from 72.9 to 77.6 µs and its sphere-pile P95 increased from 232.5 to 247.6 µs. The full CSV records the first optimized run.

Butter met all eight geometry gates. Jolt met five at this iteration budget. Maximum centre displacement exceeded 0.20 m in the stack (0.992 m), mass-ratio (0.454 m) and obstacles (0.992 m) scenes. Butter's stack and mass-ratio P50 values include frames spent asleep. The moving sphere pile generated 1,898 measured heap allocations in Butter across 360 frames. These samples include initial impacts and changing contact and broadphase capacity. The other seven Butter scenes generated zero. [Full baseline CSV](bench-3d-jolt-baseline.csv)
