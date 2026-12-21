#include "butter/butter.h"
#include "butter/core/jobs.h"
#include "butter/core/profiler.h"
#include "butter/math/simd/simd.h"
#include "butter/tools/debug_draw.h"
#include <iostream>

namespace {
struct NullDebug2D final : butter::tools::DebugRenderer2D {
    std::size_t primitives{0};
    void draw_line(butter::math::Vec2, butter::math::Vec2, butter::tools::DebugColor) override { ++primitives; }
    void draw_circle(butter::math::Vec2, float, butter::tools::DebugColor) override { ++primitives; }
};
} // namespace

int main() {
    using namespace butter;

    core::InternalThreadPool pool(3);
    core::PhysicsProfiler profiler(true, 128);
    physics2d::World world;
    world.mutable_config().parallel_for = core::make_world_parallel_for(pool, 1);

    for (int isl = 0; isl < 8; ++isl) {
        const float ox = isl * 8.0f;
        world.create_body().static_body().at(ox, -0.5f).box(3.0f, 0.5f).build();
        for (int i = 0; i < 10; ++i)
            world.create_body().dynamic().at(ox + (i % 5) * 0.7f - 1.4f, 0.5f + (i / 5) * 0.8f).circle(0.32f).build();
    }

    for (int i = 0; i < 60; ++i)
        profiler.step_and_record(world, 1.0f / 60.0f);

    NullDebug2D dbg;
    tools::debug_draw(world, dbg, tools::DebugDrawAll);
    const auto sum = profiler.summarize();
    std::cout << "[Performance Lab] SIMD=" << math::simd::backend_name()
              << " workers=" << pool.worker_count()
              << " mean_ms=" << sum.mean_ms << " p95_ms=" << sum.p95_ms
              << " debug_primitives=" << dbg.primitives << "\n";
    return 0;
}
