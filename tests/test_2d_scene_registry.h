#pragma once

#include <butter/physics2d/butter2d.h>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace butter::physics2d::scenes {

struct SceneHandle {
    std::string name;
    std::vector<Body *> tracked_bodies;
    Body *top_body{nullptr};
    Body *projectile{nullptr};
    float expected_top_y{0.0f};
    float ground_top_y{0.0f};
    bool has_top_height_metric{false};
};

inline std::uint32_t next_rng(std::uint32_t &state) {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

inline float rng_float(std::uint32_t &state, float lo, float hi) {
    const float t = float(next_rng(state) & 0x00FFFFFFu) / float(0x01000000u);
    return lo + (hi - lo) * t;
}

inline void add_ground(World &world, float half_w = 120.0f, float half_h = 1.0f, float y = -1.0f) {
    world.create_body()
        .static_body()
        .at(0.0f, y)
        .box(half_w, half_h)
        .friction(0.6f)
        .restitution(0.0f)
        .build();
}

inline SceneHandle build_free_fall_1000(World &world) {
    SceneHandle h{"FreeFall1000"};
    h.tracked_bodies.reserve(1000);
    for (int i = 0; i < 1000; ++i) {
        const float x = float(i % 40) * 2.5f - 50.0f;
        const float y = 20.0f + float(i / 40) * 2.5f;
        auto &b = world.create_body()
            .dynamic()
            .at(x, y)
            .box(0.4f, 0.4f)
            .mass(1.0f)
            .friction(0.5f)
            .build();
        h.tracked_bodies.push_back(&b);
    }
    return h;
}

inline SceneHandle build_tall_stack(World &world, int count, const char *name) {
    SceneHandle h{name};
    add_ground(world, 60.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    const float half = 0.5f;
    h.tracked_bodies.reserve(std::size_t(count));
    for (int i = 0; i < count; ++i) {
        auto &b = world.create_body()
            .dynamic()
            .at(0.0f, half + float(i) * (2.0f * half))
            .box(half, half)
            .mass(1.0f)
            .friction(0.6f)
            .restitution(0.0f)
            .build();
        h.tracked_bodies.push_back(&b);
        h.top_body = &b;
    }
    h.expected_top_y = half + float(count - 1) * (2.0f * half);
    h.has_top_height_metric = true;
    return h;
}

inline SceneHandle build_pyramid_20(World &world) {
    SceneHandle h{"Pyramid20"};
    add_ground(world, 80.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    const int base = 20;
    const float half = 0.5f;
    const float dx = 1.05f;
    const float dy = 1.0f;
    for (int row = 0; row < base; ++row) {
        const int cols = base - row;
        const float start_x = -0.5f * float(cols - 1) * dx;
        const float y = half + float(row) * dy;
        for (int col = 0; col < cols; ++col) {
            auto &b = world.create_body()
                .dynamic()
                .at(start_x + float(col) * dx, y)
                .box(half, half)
                .mass(1.0f)
                .friction(0.6f)
                .restitution(0.0f)
                .build();
            h.tracked_bodies.push_back(&b);
            if (row == base - 1)
                h.top_body = &b;
        }
    }
    h.expected_top_y = half + float(base - 1) * dy;
    h.has_top_height_metric = true;
    return h;
}

inline SceneHandle build_mass_ratio(World &world) {
    SceneHandle h{"MassRatio"};
    add_ground(world, 60.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    const float half = 0.5f;
    const int light_count = 10;
    for (int i = 0; i < light_count; ++i) {
        auto &b = world.create_body()
            .dynamic()
            .at(0.0f, half + float(i) * (2.0f * half))
            .box(half, half)
            .mass(1.0f)
            .friction(0.6f)
            .restitution(0.0f)
            .build();
        h.tracked_bodies.push_back(&b);
    }
    auto &heavy = world.create_body()
        .dynamic()
        .at(0.0f, half + float(light_count) * (2.0f * half))
        .box(half, half)
        .mass(50.0f)
        .friction(0.6f)
        .restitution(0.0f)
        .build();
    h.tracked_bodies.push_back(&heavy);
    h.top_body = &heavy;
    h.expected_top_y = half + float(light_count) * (2.0f * half);
    h.has_top_height_metric = true;
    return h;
}

inline SceneHandle build_mixed_islands(World &world) {
    // 24 quiet/settling 6-high stacks + 4 active colliding clusters.
    // Primary target for island-level dual-bucket adaptive substeps & gating.
    SceneHandle h{"MixedIslands"};
    add_ground(world, 220.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    const float half = 0.5f;
    for (int s = 0; s < 24; ++s) {
        const float cx = -110.0f + float(s) * 8.0f;
        for (int i = 0; i < 6; ++i) {
            auto &b = world.create_body()
                .dynamic()
                .at(cx, half + float(i) * (2.0f * half))
                .box(half, half)
                .mass(1.0f)
                .friction(0.6f)
                .restitution(0.0f)
                .build();
            h.tracked_bodies.push_back(&b);
        }
    }
    // 4 active bouncing/tumbling clusters inside walled pens on the right
    std::uint32_t rng = 0x51A7C0DEu;
    for (int p = 0; p < 4; ++p) {
        const float px = 100.0f + float(p) * 16.0f;
        world.create_body().static_body().at(px - 6.0f, 5.0f).box(0.5f, 6.0f).friction(0.2f).build();
        world.create_body().static_body().at(px + 6.0f, 5.0f).box(0.5f, 6.0f).friction(0.2f).build();
        for (int k = 0; k < 10; ++k) {
            auto &b = world.create_body()
                .dynamic()
                .at(px + rng_float(rng, -4.0f, 4.0f), 1.5f + float(k) * 1.1f)
                .box(0.45f, 0.45f)
                .mass(1.0f)
                .friction(0.2f)
                .restitution(0.85f)
                .velocity(rng_float(rng, -8.0f, 8.0f), rng_float(rng, -2.0f, 6.0f))
                .build();
            h.tracked_bodies.push_back(&b);
        }
    }
    return h;
}

inline SceneHandle build_chaos_300(World &world) {
    SceneHandle h{"Chaos300"};
    add_ground(world, 30.0f, 1.0f, -1.0f);
    world.create_body().static_body().at(-25.0f, 18.0f).box(1.0f, 20.0f).friction(0.3f).build();
    world.create_body().static_body().at(25.0f, 18.0f).box(1.0f, 20.0f).friction(0.3f).build();
    h.ground_top_y = 0.0f;
    std::uint32_t rng = 0xC4A05300u;
    h.tracked_bodies.reserve(300);
    for (int i = 0; i < 300; ++i) {
        const float x = -18.0f + float(i % 20) * 1.9f + rng_float(rng, -0.2f, 0.2f);
        const float y = 1.0f + float(i / 20) * 1.6f;
        auto &b = world.create_body()
            .dynamic()
            .at(x, y)
            .box(0.45f, 0.45f)
            .mass(1.0f)
            .friction(0.4f)
            .restitution(0.25f)
            .velocity(rng_float(rng, -6.0f, 6.0f), rng_float(rng, -3.0f, 3.0f))
            .build();
        h.tracked_bodies.push_back(&b);
    }
    return h;
}

inline SceneHandle build_chain_24(World &world) {
    SceneHandle h{"Chain24"};
    auto &anchor = world.create_body()
        .static_body()
        .at(0.0f, 26.0f)
        .box(0.5f, 0.5f)
        .build();
    Body *prev = &anchor;
    const float link_len = 1.0f;
    for (int i = 0; i < 24; ++i) {
        auto &link = world.create_body()
            .dynamic()
            .at(float(i + 1) * link_len, 26.0f)
            .box(0.45f, 0.15f)
            .mass(1.0f)
            .friction(0.3f)
            .build();
        world.add_hinge_joint(*prev, link, {float(i) * link_len + 0.5f * link_len, 26.0f});
        h.tracked_bodies.push_back(&link);
        prev = &link;
    }
    h.top_body = prev;
    return h;
}

inline SceneHandle build_collapse_400(World &world) {
    SceneHandle h{"Collapse400"};
    add_ground(world, 80.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    const float half = 0.45f;
    for (int row = 0; row < 20; ++row) {
        for (int col = 0; col < 20; ++col) {
            const float x = (float(col) - 9.5f) * 1.02f + (row % 2 ? 0.15f : -0.15f);
            const float y = half + float(row) * 0.92f;
            auto &b = world.create_body()
                .dynamic()
                .at(x, y)
                .box(half, half)
                .mass(1.0f)
                .friction(0.4f)
                .restitution(0.1f)
                .build();
            h.tracked_bodies.push_back(&b);
        }
    }
    // Heavy wrecking ball hitting the base
    auto &ball = world.create_body()
        .dynamic()
        .at(-22.0f, 4.0f)
        .circle(1.5f)
        .mass(80.0f)
        .velocity(28.0f, 0.0f)
        .bullet(true)
        .build();
    h.projectile = &ball;
    h.tracked_bodies.push_back(&ball);
    return h;
}

inline SceneHandle build_slow_platform_fast_body(World &world) {
    SceneHandle h{"SlowPlatformFastBody"};
    add_ground(world, 80.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    // Resting 10-high wall/stack of boxes
    for (int i = 0; i < 10; ++i) {
        auto &b = world.create_body()
            .dynamic()
            .at(0.0f, 0.5f + float(i) * 1.0f)
            .box(0.5f, 0.5f)
            .mass(2.0f)
            .friction(0.6f)
            .build();
        h.tracked_bodies.push_back(&b);
    }
    // Fast bullet fired from the left after a travel distance so the stack settles first
    auto &bullet = world.create_body()
        .dynamic()
        .at(-35.0f, 3.0f)
        .circle(0.25f)
        .mass(1.5f)
        .velocity(60.0f, 0.0f)
        .bullet(true)
        .build();
    h.projectile = &bullet;
    h.tracked_bodies.push_back(&bullet);
    return h;
}

inline SceneHandle build_sleep_field_1000(World &world) {
    SceneHandle h{"SleepField1000"};
    add_ground(world, 600.0f, 1.0f, -1.0f);
    h.ground_top_y = 0.0f;
    h.tracked_bodies.reserve(1000);
    for (int i = 0; i < 1000; ++i) {
        const float x = (float(i) - 500.0f) * 1.15f;
        auto &b = world.create_body()
            .dynamic()
            .at(x, 0.5f)
            .box(0.5f, 0.5f)
            .mass(1.0f)
            .friction(0.6f)
            .build();
        h.tracked_bodies.push_back(&b);
    }
    return h;
}

inline std::vector<std::string> all_scene_names() {
    return {
        "FreeFall1000",
        "TallStack32",
        "TallStack64",
        "Pyramid20",
        "MassRatio",
        "MixedIslands",
        "Chaos300",
        "Chain24",
        "Collapse400",
        "SlowPlatformFastBody",
        "SleepField1000",
    };
}

inline SceneHandle build_scene(const std::string &name, World &world) {
    if (name == "FreeFall1000") return build_free_fall_1000(world);
    if (name == "TallStack32") return build_tall_stack(world, 32, "TallStack32");
    if (name == "TallStack64") return build_tall_stack(world, 64, "TallStack64");
    if (name == "Pyramid20") return build_pyramid_20(world);
    if (name == "MassRatio") return build_mass_ratio(world);
    if (name == "MixedIslands") return build_mixed_islands(world);
    if (name == "Chaos300") return build_chaos_300(world);
    if (name == "Chain24") return build_chain_24(world);
    if (name == "Collapse400") return build_collapse_400(world);
    if (name == "SlowPlatformFastBody") return build_slow_platform_fast_body(world);
    if (name == "SleepField1000") return build_sleep_field_1000(world);
    return build_tall_stack(world, 32, "TallStack32");
}

} // namespace butter::physics2d::scenes
