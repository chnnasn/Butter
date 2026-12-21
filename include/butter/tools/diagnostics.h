#pragma once

#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace butter::tools {

enum class DeterminismLevel : std::uint8_t {
    Level0_Performance = 0,
    Level1_SameProcess = 1,
    Level2_ThreadInvariant = 2,
    Level3_CrossCompiler = 3,
    Level4_CrossPlatform = 4
};

struct WorldAuditReport {
    std::size_t body_count{0};
    std::size_t nan_or_inf_bodies{0};
    std::size_t active_dynamic{0};
    std::size_t sleeping_dynamic{0};
    std::size_t static_bodies{0};
    std::size_t kinematic_bodies{0};
    bool healthy() const noexcept { return nan_or_inf_bodies == 0; }
};

inline WorldAuditReport audit_world(const physics2d::World &world) noexcept {
    WorldAuditReport r{};
    r.body_count = world.body_count();
    world.for_each_body([&](const physics2d::Body &b) {
        const bool ok = std::isfinite(b.transform.position.x) && std::isfinite(b.transform.position.y) &&
                        std::isfinite(b.transform.angle) && std::isfinite(b.velocity.x) &&
                        std::isfinite(b.velocity.y) && std::isfinite(b.angular_velocity);
        if (!ok) ++r.nan_or_inf_bodies;
        if (b.type == physics2d::BodyType::Static) ++r.static_bodies;
        else if (b.type == physics2d::BodyType::Kinematic) ++r.kinematic_bodies;
        else if (b.sleeping) ++r.sleeping_dynamic;
        else ++r.active_dynamic;
    });
    return r;
}

inline WorldAuditReport audit_world(const physics3d::World &world) noexcept {
    WorldAuditReport r{};
    r.body_count = world.body_count();
    world.for_each_body([&](const physics3d::Body &b) {
        const bool ok = std::isfinite(b.transform.position.x) && std::isfinite(b.transform.position.y) &&
                        std::isfinite(b.transform.position.z) && std::isfinite(b.transform.rotation.w) &&
                        std::isfinite(b.transform.rotation.x) && std::isfinite(b.transform.rotation.y) &&
                        std::isfinite(b.transform.rotation.z) && std::isfinite(b.velocity.x) &&
                        std::isfinite(b.velocity.y) && std::isfinite(b.velocity.z) &&
                        std::isfinite(b.angular_velocity.x) && std::isfinite(b.angular_velocity.y) &&
                        std::isfinite(b.angular_velocity.z);
        if (!ok) ++r.nan_or_inf_bodies;
        if (b.type == physics3d::BodyType::Static) ++r.static_bodies;
        else if (b.type == physics3d::BodyType::Kinematic) ++r.kinematic_bodies;
        else if (b.sleeping) ++r.sleeping_dynamic;
        else ++r.active_dynamic;
    });
    return r;
}

// Deferred command queue allowing safe structural/property mutations while callbacks
// or parallel gameplay tasks are active; flushed atomically before World::step().
template <typename WorldT>
class DeferredCommandQueue {
  public:
    using Command = std::function<void(WorldT &)>;

    void enqueue(Command cmd) {
        if (cmd)
            commands_.push_back(std::move(cmd));
    }

    void destroy_body(typename WorldT::BodyId id) {
        enqueue([id](WorldT &w) {
            if (auto *b = w.body(id))
                w.destroy_body(*b);
        });
    }

    std::size_t pending() const noexcept { return commands_.size(); }
    bool empty() const noexcept { return commands_.empty(); }
    void clear() noexcept { commands_.clear(); }

    void flush(WorldT &world) {
        auto local = std::move(commands_);
        commands_.clear();
        for (auto &cmd : local)
            cmd(world);
    }

  private:
    std::vector<Command> commands_;
};

using DeferredCommandQueue2D = DeferredCommandQueue<physics2d::World>;
using DeferredCommandQueue3D = DeferredCommandQueue<physics3d::World>;

} // namespace butter::tools
