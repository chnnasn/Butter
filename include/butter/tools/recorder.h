#pragma once

#include "butter/tools/snapshot.h"
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace butter::tools {

struct RecordedFrame {
    std::uint64_t tick{0};
    std::uint64_t state_hash{0};
    WorldSnapshot snapshot;
};

struct DeterminismDiff {
    bool identical{true};
    std::size_t first_divergent_frame{0};
    std::uint64_t tick{0};
    std::uint64_t hash_a{0};
    std::uint64_t hash_b{0};
};

// Physics Recorder supporting frame capture, single-frame scrubbing, and determinism diffing.
class PhysicsRecorder {
  public:
    explicit PhysicsRecorder(SnapshotKind kind = SnapshotKind::Simulation) noexcept : kind_(kind) {}

    void clear() { frames_.clear(); }
    std::size_t frame_count() const noexcept { return frames_.size(); }
    const std::vector<RecordedFrame> &frames() const noexcept { return frames_; }

    template <typename WorldT>
    void record(const WorldT &world, std::uint64_t tick) {
        frames_.push_back(RecordedFrame{tick, compute_state_hash(world), save_state(world, kind_, tick)});
    }

    template <typename WorldT>
    bool seek(WorldT &world, std::size_t frame_index) const {
        if (frame_index >= frames_.size())
            return false;
        restore_state(world, frames_[frame_index].snapshot);
        return true;
    }

    static DeterminismDiff compare(const PhysicsRecorder &a, const PhysicsRecorder &b) noexcept {
        DeterminismDiff diff{};
        const std::size_t n = std::min(a.frames_.size(), b.frames_.size());
        for (std::size_t i = 0; i < n; ++i) {
            if (a.frames_[i].state_hash != b.frames_[i].state_hash) {
                diff.identical = false;
                diff.first_divergent_frame = i;
                diff.tick = a.frames_[i].tick;
                diff.hash_a = a.frames_[i].state_hash;
                diff.hash_b = b.frames_[i].state_hash;
                return diff;
            }
        }
        if (a.frames_.size() != b.frames_.size()) {
            diff.identical = false;
            diff.first_divergent_frame = n;
        }
        return diff;
    }

  private:
    SnapshotKind kind_{SnapshotKind::Simulation};
    std::vector<RecordedFrame> frames_;
};

} // namespace butter::tools
