# Snapshots, Rollback & Determinism / 快照、回滚与确定性

Headers: `butter/tools/snapshot.h`, `butter/tools/recorder.h`, `butter/tools/diagnostics.h`.

## Snapshot Types / 三类快照

| Type | Use Case / 用途 |
|---|---|
| `SnapshotKind::Transform` | Editor preview / lightweight pose save / 编辑器预览 |
| `SnapshotKind::Simulation` | Complete simulation save & restore / 完整模拟恢复 |
| `SnapshotKind::Rollback` | High-frequency networked rollback via `RollbackBuffer` / 高频网络回滚 |

Snapshots are pointer-free, little-endian binary payloads with FNV-1a checksums and `-0.0f` canonicalization.

## Determinism Levels / 确定性等级

- **Level 1 (Same-process repeat)**: Verified by `compute_state_hash(world)` across identical runs in 2D and 3D.
- **Level 2 (Thread-count invariant)**: Verified across 1, 2, and 4 worker threads on multi-island 2D & 3D worlds.
- **Divergence Debugging**: Use `PhysicsRecorder::record(world, tick)` and `PhysicsRecorder::compare(recA, recB)` to pinpoint `first_divergent_frame` and `seek(world, frame)`.
