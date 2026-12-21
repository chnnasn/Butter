#pragma once

#include "butter/core/jobs.h"
#include "butter/physics3d/world.h"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace butter::physics3d {

struct RaycastAllResult {
    std::size_t count{0};
    bool overflow{false};
};

struct RayQuery3D {
    Vec3 origin{};
    Vec3 direction{0.0f, 0.0f, -1.0f};
    float max_distance{std::numeric_limits<float>::max()};
};

struct DistanceResult3D {
    std::size_t body_index{0};
    Vec3 point_a{};
    Vec3 point_b{};
    Vec3 normal{};
    float distance{0.0f};
    bool inside{false};
};

inline bool raycast_any(const World &world, Vec3 origin, Vec3 direction,
                        float max_distance = std::numeric_limits<float>::max(),
                        const World::QueryFilter &filter = {}) {
    return world.raycast(origin, direction, max_distance, filter).has_value();
}

inline RaycastAllResult raycast_all(World &world, Vec3 origin, Vec3 direction, float max_distance,
                                    std::span<RaycastHit> out_hits,
                                    const World::QueryFilter &filter = {}) {
    RaycastAllResult res{};
    if (direction.length_squared() <= 1.0e-12f || max_distance < 0.0f)
        return res;
    const Vec3 dir = direction.normalized();
    const Vec3 end = origin + dir * std::min(max_distance, 1.0e6f);
    const AABB box{origin.component_min(end), origin.component_max(end)};
    const auto candidates = world.query_aabb(box);

    auto record = [&](const RaycastHit &h) {
        if (res.count < out_hits.size()) out_hits[res.count++] = h;
        else res.overflow = true;
    };

    for (Body *b : candidates) {
        if (!b) continue;
        if (b->use_default_shape) {
            if (filter && !filter(*b, nullptr)) continue;
            if (auto hit = ray_shape_unit(origin, dir, max_distance, b->shape, b->transform, b->slot))
                record(*hit);
        } else {
            for (const auto &f : b->fixtures) {
                if (!f || (filter && !filter(*b, f.get()))) continue;
                if (auto hit = ray_shape_unit(origin, dir, max_distance, f->shape, fixture_transform(*f), b->slot))
                    record(*hit);
            }
        }
    }
    std::sort(out_hits.begin(), out_hits.begin() + static_cast<std::ptrdiff_t>(res.count),
              [](const RaycastHit &a, const RaycastHit &b) { return a.distance < b.distance; });
    return res;
}

inline std::optional<ShapeCastHit> sphere_cast(const World &world, Vec3 center, float radius,
                                               Vec3 translation, float max_fraction = 1.0f,
                                               const Body *ignore = nullptr,
                                               const World::QueryFilter &filter = {}) {
    return world.shape_cast(Sphere{radius}, {center, {}}, translation, max_fraction, ignore, filter);
}

inline std::optional<ShapeCastHit> box_cast(const World &world, Vec3 half_extents, Transform start,
                                            Vec3 translation, float max_fraction = 1.0f,
                                            const Body *ignore = nullptr,
                                            const World::QueryFilter &filter = {}) {
    return world.shape_cast(Box{half_extents}, start, translation, max_fraction, ignore, filter);
}

inline std::optional<ShapeCastHit> capsule_cast(const World &world, float radius, float half_length,
                                                Transform start, Vec3 translation,
                                                float max_fraction = 1.0f,
                                                const Body *ignore = nullptr,
                                                const World::QueryFilter &filter = {}) {
    return world.shape_cast(Capsule{radius, half_length}, start, translation, max_fraction, ignore, filter);
}

inline RaycastAllResult overlap_shape_non_alloc(World &world, const Shape &shape, Transform transform,
                                                std::span<Body *> out_bodies,
                                                const World::QueryFilter &filter = {}) {
    RaycastAllResult res{};
    const auto hits = world.overlap_shape(shape, transform, filter);
    for (Body *b : hits) {
        if (res.count < out_bodies.size()) out_bodies[res.count++] = b;
        else res.overflow = true;
    }
    return res;
}

inline std::optional<DistanceResult3D> distance_query(const World &world, Vec3 point,
                                                      float max_distance = std::numeric_limits<float>::max(),
                                                      const Body *ignore = nullptr,
                                                      const World::QueryFilter &filter = {}) {
    const auto hit = world.closest_point(point, max_distance, ignore, filter);
    if (!hit)
        return std::nullopt;
    return DistanceResult3D{hit->body_index, point, hit->point, hit->normal, hit->distance, hit->inside};
}

inline void batch_raycast(World &world, std::span<const RayQuery3D> rays,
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

} // namespace butter::physics3d
