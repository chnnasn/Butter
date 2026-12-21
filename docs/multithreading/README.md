# Multithreading & JobSystem / 多线程物理流水线

Header / 头文件: `#include <butter/core/jobs.h>`

## Three Scheduling Modes / 三种调度模式

1. `SingleThreadJobSystem`: Zero-thread deterministic serial execution.
2. `InternalThreadPool`: Built-in header-only thread pool with atomic batch claiming and calling-thread participation.
3. `ExternalJobSystem`: Adapter to plug in your engine's thread pool (e.g. TomCat Job System).

## Connecting to World / 接入物理世界

```cpp
butter::core::InternalThreadPool pool(3); // 3 workers + calling thread = 4 threads
world.mutable_config().parallel_for = butter::core::make_world_parallel_for(pool, 1);
```

- Independent solver islands execute in parallel while producing identical state hashes across 1/2/4 threads (Level 2 determinism).
- Batch spatial queries (`batch_raycast`) also accept `core::JobSystem*` inside a synchronized `World::query_batch`.
- Small scenes automatically fall back to the single-thread path.
