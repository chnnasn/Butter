#pragma once

#include "butter/physics2d/world.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace butter::physics2d {

struct TileRect {
    int x{0}, y{0}, width{0}, height{0};
};

// Composite collider outline merger: greedily merges adjacent solid cells on a
// 2D grid into maximal non-overlapping rectangles, drastically reducing fixture count
// and eliminating internal tile seam snags.
class CompositeCollider2D {
  public:
    static std::vector<TileRect> merge_grid(int cols, int rows,
                                            const std::vector<std::uint8_t> &solid) {
        std::vector<TileRect> rects;
        if (cols <= 0 || rows <= 0 || solid.size() < static_cast<std::size_t>(cols * rows))
            return rects;
        std::vector<std::uint8_t> visited(static_cast<std::size_t>(cols * rows), 0);
        auto is_avail = [&](int x, int y) {
            const std::size_t idx = static_cast<std::size_t>(y * cols + x);
            return solid[idx] != 0 && !visited[idx];
        };
        for (int y = 0; y < rows; ++y) {
            for (int x = 0; x < cols; ++x) {
                if (!is_avail(x, y))
                    continue;
                int w = 1;
                while (x + w < cols && is_avail(x + w, y))
                    ++w;
                int h = 1;
                bool can_grow = true;
                while (y + h < rows && can_grow) {
                    for (int dx = 0; dx < w; ++dx) {
                        if (!is_avail(x + dx, y + h)) {
                            can_grow = false;
                            break;
                        }
                    }
                    if (can_grow)
                        ++h;
                }
                for (int dy = 0; dy < h; ++dy)
                    for (int dx = 0; dx < w; ++dx)
                        visited[static_cast<std::size_t>((y + dy) * cols + (x + dx))] = 1;
                rects.push_back({x, y, w, h});
            }
        }
        return rects;
    }

    // Build a single static compound body owning merged Box fixtures for all rectangles.
    static Body &build_body(World &world, const std::vector<TileRect> &rects,
                            Vec2 tile_size, Vec2 origin = {}, const Material &material = {},
                            std::uint32_t group = 1, std::uint32_t mask = 0xffffffffu) {
        Body &body = world.create_empty_body();
        body.type = BodyType::Static;
        body.mass = body.inverse_mass = body.inertia = body.inverse_inertia = 0.0f;
        body.auto_mass = false;
        body.transform = {origin, 0.0f};
        for (const auto &r : rects) {
            Fixture f;
            const float hx = 0.5f * static_cast<float>(r.width) * tile_size.x;
            const float hy = 0.5f * static_cast<float>(r.height) * tile_size.y;
            f.shape = Box{{hx, hy}};
            f.local = {{(static_cast<float>(r.x) + 0.5f * static_cast<float>(r.width)) * tile_size.x,
                        (static_cast<float>(r.y) + 0.5f * static_cast<float>(r.height)) * tile_size.y},
                       0.0f};
            f.material = material;
            f.collision_group = group;
            f.collision_mask = mask;
            world.add_fixture(body, f);
        }
        return body;
    }
};

// High-level Tilemap collider helper for 2D platformers and top-down maps.
struct TilemapCollider2D {
    int cols{0};
    int rows{0};
    Vec2 tile_size{1.0f, 1.0f};
    Vec2 origin{};
    Material material{};
    std::uint32_t collision_group{1};
    std::uint32_t collision_mask{0xffffffffu};
    std::vector<std::uint8_t> tiles;

    TilemapCollider2D(int c, int r, Vec2 size = {1.0f, 1.0f}, Vec2 orig = {})
        : cols(c), rows(r), tile_size(size), origin(orig),
          tiles(static_cast<std::size_t>(std::max(0, c) * std::max(0, r)), 0) {}

    void set_tile(int x, int y, bool solid = true) {
        if (x >= 0 && x < cols && y >= 0 && y < rows)
            tiles[static_cast<std::size_t>(y * cols + x)] = solid ? 1u : 0u;
    }

    bool tile(int x, int y) const noexcept {
        if (x < 0 || x >= cols || y < 0 || y >= rows)
            return false;
        return tiles[static_cast<std::size_t>(y * cols + x)] != 0;
    }

    std::vector<TileRect> merged_rectangles() const {
        return CompositeCollider2D::merge_grid(cols, rows, tiles);
    }

    Body &build(World &world) const {
        return CompositeCollider2D::build_body(world, merged_rectangles(), tile_size, origin,
                                               material, collision_group, collision_mask);
    }
};

} // namespace butter::physics2d
