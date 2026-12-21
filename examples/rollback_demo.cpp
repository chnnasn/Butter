#include "butter/butter.h"
#include "butter/tools/recorder.h"
#include "butter/tools/snapshot.h"
#include <cassert>
#include <iostream>

int main() {
    using namespace butter;

    physics2d::World world;
    world.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    for (int i = 0; i < 6; ++i)
        world.create_body().dynamic().at(-1.0f + i * 0.4f, 2.0f + i * 0.8f).circle(0.35f).build();

    tools::RollbackBuffer ring(32);
    for (uint64_t tick = 0; tick < 30; ++tick) {
        ring.push(tools::save_state(world, tools::SnapshotKind::Rollback, tick));
        world.step(1.0f / 60.0f);
    }
    const uint64_t forward_hash = tools::compute_state_hash(world);

    // Rewind 15 ticks and resimulate deterministically.
    const auto *snap = ring.find(15);
    assert(snap != nullptr);
    tools::restore_state(world, *snap);
    for (uint64_t tick = 15; tick < 30; ++tick)
        world.step(1.0f / 60.0f);
    const uint64_t replayed_hash = tools::compute_state_hash(world);

    std::cout << "[Rollback Demo] forward_hash=0x" << std::hex << forward_hash
              << " replayed_hash=0x" << replayed_hash << " match=" << std::dec
              << (forward_hash == replayed_hash) << "\n";
    return forward_hash == replayed_hash ? 0 : 1;
}
