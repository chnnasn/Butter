# Butter examples and diagnostics

[中文](README.zh-CN.md)

Run these commands from the repository root. The 2D examples use `butter::physics2d` and the 3D examples use `butter::physics3d`.

| Target | Purpose | Extra dependency |
| --- | --- | --- |
| `hello_butter` | Minimal 3D simulation | None |
| `falling_boxes` | 3D falling bodies | None |
| `chain` | 3D joint chain | None |
| `playground` | 3D console example | None |
| `physics2d_playground` | Console 2D box simulation | None |
| `platformer_2d` | 2D character controller, tilemap merger, one-way platform | None |
| `character_demo_3d` | 3D character controller (steps, slopes, pushing) | None |
| `bullet_stress` | 2D & 3D high-speed CCD bullets vs thin walls | None |
| `joint_gallery` | 2D & 3D joints including breakable distance joint | None |
| `terrain_demo` | 3D heightfield terrain collision | None |
| `vehicle_demo` | 3D 4-wheel RaycastVehicle3D with gearbox | None |
| `ragdoll_demo` | 3D 11-bone humanoid ragdoll with limits & hit impulse | None |
| `rope_bridge` | 3D XPBD rope bridge with dynamic body attachment | None |
| `water_demo` | 3D BuoyancyVolume3D with flow and drag | None |
| `rollback_demo` | Deterministic RollbackBuffer rewind & resimulation | None |
| `performance_lab` | Multithreaded islands + PhysicsProfiler + DebugDraw | None |
| `exploding_crates` | Interactive 3D explosion and fracture | GLFW and OpenGL |

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_EXAMPLES=ON
cmake --build build --config Release
```

Run `./build/examples/physics2d_playground` with a single-configuration generator,
or `./build/examples/Release/physics2d_playground.exe` with Visual Studio.
`physics2d_playground` is a console example, not an interactive renderer.

## Exploding crate stack

A GLFW-rendered 3D physics demo built with Butter.

## What It Shows

- Crates fall from the air under gravity.
- They collide, tumble, and settle into a stack through real physics.
- The demo triggers a blast automatically after the initial three-second
  settling period; press `Space` to trigger it earlier.
- Crates that receive a strong enough explosion impulse fracture into smaller debris.
- Fragments and surviving crates fly outward along different trajectories, then slow down and rest.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_EXAMPLES=ON -DBUTTER_GLFW_DIR=E:/Github/glfw
cmake --build build --config Release --target exploding_crates
```

## Run

```bash
./build/examples/exploding_crates
```

On Windows, run:

```bash
build/examples/Release/exploding_crates.exe
```

## Controls

| Input | Action |
| --- | --- |
| `Space` | Detonate |
| `P` | Pause / resume |
| `R` | Reset the scene |
| Mouse drag | Rotate camera |
| Mouse wheel | Zoom |
| `Left` / `Right` | Slow down / speed up simulation |
| `Esc` | Quit |

## Physics Details

- Sustained blast force field pushes bodies over several frames.
- Off-center impulses give crates tumbling rotation.
- Contact velocity includes angular velocity, so spinning fragments are slowed by friction.
- Linear and angular damping let debris lose energy and settle.

## Reproduce the measurements and charts

[Latest paired results](../docs/benchmarks/2026-12-21/focus/README.md) cover all 20 workloads and measure the cost of checking direct 2D field edits. See the [previous dynamic tree and solver results](../docs/benchmarks/2026-12-21/dual/README.md) for comparison. The figures below predate both rounds.

The headless benchmarks time physics steps or entire ray batches. Each entry is the median of three P95s. The 2026-12-21 run used the Butter sources identified by the recorded hashes. Release passed **42/42**. Seven targeted 2D suites also passed in Debug.

| Workload | Butter P95 (µs) | Reference P95 (µs) |
|---|---:|---:|
| 2D · 200-box pile | 6.8 | 25.5 (Box2D 3.2.0) |
| 2D · 100 grid rays | 27.9 | 18.0 (Box2D 3.2.0) |
| 3D · 256 closest-hit rays | 30.5 | 46.6 (Jolt 5.7.0) |
| 3D · 32 high-speed spheres hitting a wall | 17.0 | 26.2 (Jolt 5.7.0) |

[Charts for all 20 scenes](../README.md#2d-and-3d-benchmarks) · [Raw CSVs and build fingerprints](../docs/benchmarks/2026-12-21)

The 2D `all` and `extended` suites cover eight and four scenes. Each engine runs three rounds per scene with natural sleep. Butter uses eight velocity iterations and one substep. The main chart uses Box2D 3.2.0 with one worker and four native substeps (`box2d4`). Its iteration count is unavailable, written as zero in the CSV. Omitting `box2d4` sets both engines to the same substep count for the supplemental `*-single.csv` runs. Each round warms up for 60 steps (300 for `sleep_stack`) and measures 300. The 3D driver runs Butter, Jolt, Jolt, Butter and pools the two trials per engine for each P95. Each trial warms up for 15 steps and measures 180. Launch the driver three times. A 3D geometry gate failure produces a complete CSV and exit code 1. These rows remain visible in the chart.

These commands use PowerShell and Visual Studio on Windows. Plotting requires Python and Matplotlib. Box2D 3.2.0 requires CMake 3.22 or newer and a C compiler. For offline builds supply matching release sources through `BUTTER_BOX2D_SOURCE_DIR` and `BUTTER_JOLT_SOURCE_DIR` to the corresponding configure commands. Single-configuration generators omit the executable path’s `Release/` component.

For the two forced-awake runs, all dynamic bodies wake before each timed step. [Direct solver conditions and paired measurements](../docs/benchmarks/2026-12-21/README.md#2d-直接求解)

~~~powershell
cmake -S . -B build/readme-2d -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_BENCHMARKS=ON -DBUTTER_COMPARE_BOX2D=ON
cmake -S . -B build/readme-3d -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_BENCHMARKS=ON -DBUTTER_COMPARE_JOLT=ON
cmake --build build/readme-2d --config Release --target bench_2d_compare
cmake --build build/readme-3d --config Release --target bench_3d_compare

$out = New-Item -Force -ItemType Directory build/readme-results
$proc = Get-Process -Id $PID
$previous = $proc.ProcessorAffinity
try {
    $proc.ProcessorAffinity = [IntPtr]4
    foreach ($set in 'all','extended') {
        & ./build/readme-2d/benchmarks/Release/bench_2d_compare.exe $set 300 1000 8 1 natural optimized box2d4 2> "$out/2d-$set.metadata.txt" | Set-Content -Encoding ascii "$out/2d-$set.csv"
        if ($LASTEXITCODE -ne 0) { throw "Incomplete 2D run" }
        & ./build/readme-2d/benchmarks/Release/bench_2d_compare.exe $set 300 1000 8 1 natural optimized 2> "$out/2d-$set-single.metadata.txt" | Set-Content -Encoding ascii "$out/2d-$set-single.csv"
        if ($LASTEXITCODE -ne 0) { throw "Incomplete 2D run" }
    }
    foreach ($scene in 'chain','box_pile') {
        & ./build/readme-2d/benchmarks/Release/bench_2d_compare.exe $scene 300 1000 8 1 awake optimized box2d4 2> "$out/2d-$scene-awake.metadata.txt" | Set-Content -Encoding ascii "$out/2d-$scene-awake.csv"
        if ($LASTEXITCODE -ne 0) { throw "Incomplete forced-awake run" }
    }
    foreach ($i in 1..3) {
        & ./build/readme-3d/benchmarks/Release/bench_3d_compare.exe 2> "$out/3d-$i.metadata.txt" | Set-Content -Encoding ascii "$out/3d-$i.csv"
        $code = $LASTEXITCODE
        $rows = Import-Csv "$out/3d-$i.csv"
        if ($rows.Count -ne 16 -or $code -ne [int]($rows.result -contains 'FAIL')) { throw "Incomplete 3D run" }
    }
} finally {
    $proc.ProcessorAffinity = $previous
}
python benchmarks/plot_readme_results.py build/readme-results
~~~

To regenerate both figures and the summary from the published CSVs:

~~~sh
python benchmarks/plot_readme_results.py docs/benchmarks/2026-12-21
~~~

## 2D regressions and benchmarks

Enable tests and the internal benchmark explicitly:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_TESTS=ON -DBUTTER_BUILD_BENCHMARKS=ON
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Visual Studio / Windows commands:

```powershell
.\build\tests\Release\test_2d_ccd.exe
.\build\tests\Release\test_2d_tomcat_stack.exe 1000 circles 360
.\build\tests\Release\test_2d_tomcat_stack.exe 500 boxes 3600
.\build\tests\Release\test_2d_tomcat_stack.exe 1000 boxes 3600
.\build\benchmarks\Release\bench_2d.exe 1000 circles
.\build\benchmarks\Release\bench_2d.exe 1000 boxes
.\build\benchmarks\Release\bench_2d.exe 1000 boxes awake
.\build\benchmarks\Release\bench_suite_80.exe --mode natural
```

For single-configuration builds, omit `Release/` and `.exe`. The stack executable
takes body count, `circles`/`boxes`, then total steps (including the first 60 warm-up
steps). The 3,600-step runs observe 60 seconds, checking floor geometry, time and
CCD failures. Thin-wall tests also cover rotation, compound offsets and polygons with 4, 16, 17 and 64 vertices.

`bench_2d` reports active and sleeping costs, active-body steps and allocations. Its `awake` option wakes all bodies each step to isolate the effect of sleeping. `bench_suite_80` runs all 80 2D & 3D benchmark scenarios across `natural`, `awake`, and `quality` modes.

Back to the main README: [../README.md](../README.md).
