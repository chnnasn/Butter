#pragma once

#include "butter/core/jobs.h"
#include "butter/physics2d/world.h"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace butter::physics2d {

struct RaycastAllResult {
    std::size_t count{0};
    bool overflow{false};
};

struct RayQuery2D {
    Vec2 origin{};
    Vec2 direction{1.0f, 0.0f};
    float max_distance{std::numeric_limits<float>::max()};
};

struct DistanceResult2D {
    std::size_t body_index{0};
    Vec2 point_a{};
    Vec2 point_b{};
    Vec2 normal{};
    float distance{0.0f};
    bool overlapping{false};
};

// Non-allocating raycast_any (returns true on first hit).
inline bool raycast_any(const World &world, Vec2 origin, Vec2 direction,
                        float max_distance = std::numeric_limits<float>::max(),
                        const World::QueryFilter &filter = {}) {
    return world.raycast(origin, direction, max_distance, filter).has_value();
}

// Non-allocating raycast_all writing sorted hits into caller-supplied span.
inline RaycastAllResult raycast_all(World &world, Vec2 origin, Vec2 direction, float max_distance,
                                    std::span<RaycastHit> out_hits,
                                    const World::QueryFilter &filter = {}) {
    RaycastAllResult res{};
    const Vec2 dir = direction.normalized();
    if (dir.length_squared() == 0.0f || max_distance < 0.0f)
        return res;
    const Vec2 end = origin + dir * std::min(max_distance, 1.0e6f);
    const AABB ray_box{{std::min(origin.x, end.x), std::min(origin.y, end.y)},
                       {std::max(origin.x, end.x), std::max(origin.y, end.y)}};
    const auto candidates = world.query_aabb(ray_box);
    const bool px = std::abs(dir.x) < 1.0e-8f;
    const bool py = std::abs(dir.y) < 1.0e-8f;
    const float ix = px ? 0.0f : 1.0f / dir.x;
    const float iy = py ? 0.0f : 1.0f / dir.y;

    auto record = [&](const RaycastHit &h) {
        if (res.count < out_hits.size()) {
            out_hits[res.count++] = h;
        } else {
            res.overflow = true;
        }
    };

    for (Body *b : candidates) {
        if (!b) continue;
        if (b->use_default_shape) {
            if (filter && !filter(*b, nullptr)) continue;
            auto hit = (std::holds_alternative<Box>(b->shape) || std::holds_alternative<Circle>(b->shape))
                           ? ray_shape_unit_fast(origin, dir, ix, iy, px, py, max_distance, b->shape, b->transform, b->slot)
                           : ray_shape_unit(origin, dir, max_distance, b->shape, b->transform, b->slot);
            if (hit) record(*hit);
        } else {
            for (const auto &f : b->fixtures) {
                if (!f || (filter && !filter(*b, f.get()))) continue;
                const Transform ft = fixture_transform(*f);
                auto hit = (std::holds_alternative<Box>(f->shape) || std::holds_alternative<Circle>(f->shape))
                               ? ray_shape_unit_fast(origin, dir, ix, iy, px, py, max_distance, f->shape, ft, b->slot)
                               : ray_shape_unit(origin, dir, max_distance, f->shape, ft, b->slot);
                if (hit) record(*hit);
            }
        }
    }
    std::sort(out_hits.begin(), out_hits.begin() + static_cast<std::ptrdiff_t>(res.count),
              [](const RaycastHit &a, const RaycastHit &b) { return a.distance < b.distance; });
    return res;
}

inline std::optional<ShapeCastHit> circle_cast(const World &world, Vec2 center, float radius,
                                               Vec2 translation, float max_fraction = 1.0f,
                                               const Body *ignore = nullptr,
                                               const World::QueryFilter &filter = {}) {
    return world.shape_cast(Circle{radius}, {center, 0.0f}, translation, max_fraction, ignore, filter);
}

inline std::optional<ShapeCastHit> box_cast(const World &world, Vec2 half_extents, Transform start,
                                            Vec2 translation, float max_fraction = 1.0f,
                                            const Body *ignore = nullptr,
                                            const World::QueryFilter &filter = {}) {
    return world.shape_cast(Box{half_extents}, start, translation, max_fraction, ignore, filter);
}

inline std::optional<ShapeCastHit> capsule_cast(const World &world, float radius, float half_length,
                                                Transform start, Vec2 translation,
                                                float max_fraction = 1.0f,
                                                const Body *ignore = nullptr,
                                                const World::QueryFilter &filter = {}) {
    return world.shape_cast(Capsule{radius, half_length}, start, translation, max_fraction, ignore, filter);
}

// Non-allocating overlap_shape writing into caller-supplied span.
inline RaycastAllResult overlap_shape_non_alloc(World &world, const Shape &shape, Transform transform,
                                                std::span<Body *> out_bodies,
                                                const World::QueryFilter &filter = {}) {
    RaycastAllResult res{};
    const AABB area = compute_aabb(shape, transform);
    const auto candidates = world.query_aabb(area);
    for (Body *b : candidates) {
        if (!b) continue;
        bool hit = false;
        Contact c{};
        if (b->use_default_shape) {
            if ((!filter || filter(*b, nullptr)) && test(shape, transform, b->shape, b->transform, c))
                hit = true;
        } else {
            for (const auto &f : b->fixtures) {
                if (!f || (filter && !filter(*b, f.get()))) continue;
                if (test(shape, transform, f->shape, fixture_transform(*f), c)) {
                    hit = true;
                    break;
                }
            }
        }
        if (hit) {
            if (res.count < out_bodies.size()) out_bodies[res.count++] = b;
            else res.overflow = true;
        }
    }
    return res;
}

// Distance query between a query shape and the world.
inline std::optional<DistanceResult2D> distance_query(World &world, Vec2 point,
                                                      float max_distance = std::numeric_limits<float>::max(),
                                                      const Body *ignore = nullptr,
                                                      const World::QueryFilter &filter = {}) {
    const auto hit = world.closest_point(point, max_distance, ignore, filter);
    if (!hit)
        return std::nullopt;
    return DistanceResult2D{hit->body_index, point, hit->point, hit->normal, hit->distance, hit->inside};
}

// Batch raycast supporting optional parallel execution via JobSystem.
inline void batch_raycast(World &world, std::span<const RayQuery2D> rays,
                          std::span<std::optional<RaycastHit>> out_hits,
                          core::JobSystem *jobs = nullptr,
                          const World::QueryFilter &filter = {}) {
    const std::size_t n = std::min(rays.size(), out_hits.size());
    world.query_batch([&](const World::QueryBatch &batch) {
        if (jobs && n >= 16) {
            jobs->parallel_for(n, 16, [&](std::size_t begin, std::size_t end) {
                for (std::size_t i = begin; i < end; ++i)
                    out_hits[i] = batch.raycast(rays[i].origin, rays[i].direction,
                                                rays[i].max_distance, filter);
            });
        } else {
            for (std::size_t i = 0; i < n; ++i)
                out_hits[i] = batch.raycast(rays[i].origin, rays[i].direction,
                                            rays[i].max_distance, filter);
        }
    });
}

} // namespace butter::physics2d
