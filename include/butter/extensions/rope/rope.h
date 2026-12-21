#pragma once

#include "butter/math/vec2.h"
#include "butter/math/vec3.h"
#include "butter/physics2d/world.h"
#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>

namespace butter::extensions {

// XPBD 2D Rope supporting stretch, bending, dynamic body attachments, world collision,
// self-collision, tension limits / breaking, and dynamic reel-in / reel-out.
class Rope2D {
  public:
    struct Particle {
        math::Vec2 position{};
        math::Vec2 prev_position{};
        math::Vec2 velocity{};
        float inv_mass{1.0f};
        bool pinned{false};
        physics2d::Body *attached_body{nullptr};
        math::Vec2 local_anchor{};
    };

    struct Segment {
        std::size_t a{0};
        std::size_t b{0};
        float rest_length{0.25f};
        float last_tension{0.0f};
        bool broken{false};
    };

    struct Config {
        int substeps{4};
        int constraint_iterations{8};
        float stretch_compliance{0.0f};
        float bend_compliance{0.01f};
        float damping{0.01f};
        float thickness{0.05f};
        float max_tension{0.0f}; // 0 = unbreakable
        bool world_collision{false};
        bool self_collision{false};
        math::Vec2 gravity{0.0f, -9.81f};
    };

    Config config{};
    std::vector<Particle> particles;
    std::vector<Segment> segments;
    std::function<void(std::size_t segment_index, float tension)> on_break;

    static Rope2D create_line(math::Vec2 start, math::Vec2 end, std::size_t segment_count,
                              float total_mass = 1.0f, bool pin_start = true, bool pin_end = false,
                              const Config &cfg = {}) {
        Rope2D rope;
        rope.config = cfg;
        segment_count = std::max<std::size_t>(1, segment_count);
        const std::size_t n = segment_count + 1;
        rope.particles.resize(n);
        rope.segments.reserve(segment_count);
        const float pmass = total_mass / static_cast<float>(n);
        const float inv_m = pmass > 1e-6f ? 1.0f / pmass : 1.0f;
        for (std::size_t i = 0; i < n; ++i) {
            const float t = static_cast<float>(i) / static_cast<float>(segment_count);
            const math::Vec2 p = start + (end - start) * t;
            rope.particles[i].position = p;
            rope.particles[i].prev_position = p;
            rope.particles[i].inv_mass = inv_m;
        }
        if (pin_start) {
            rope.particles.front().pinned = true;
            rope.particles.front().inv_mass = 0.0f;
        }
        if (pin_end) {
            rope.particles.back().pinned = true;
            rope.particles.back().inv_mass = 0.0f;
        }
        const float seg_len = (end - start).length() / static_cast<float>(segment_count);
        for (std::size_t i = 0; i < segment_count; ++i)
            rope.segments.push_back({i, i + 1, seg_len, 0.0f, false});
        return rope;
    }

    void attach(std::size_t particle_index, physics2d::Body &body, math::Vec2 local_anchor = {}) {
        if (particle_index >= particles.size())
            return;
        auto &p = particles[particle_index];
        p.attached_body = &body;
        p.local_anchor = local_anchor;
        p.pinned = (body.type != physics2d::BodyType::Dynamic);
        if (p.pinned)
            p.inv_mass = 0.0f;
    }

    void reel(float delta_length) {
        std::size_t intact = 0;
        for (const auto &s : segments)
            if (!s.broken)
                ++intact;
        if (intact == 0)
            return;
        const float per_seg = delta_length / static_cast<float>(intact);
        for (auto &s : segments) {
            if (!s.broken)
                s.rest_length = std::max(0.01f, s.rest_length + per_seg);
        }
    }

    float total_rest_length() const noexcept {
        float sum = 0.0f;
        for (const auto &s : segments)
            if (!s.broken)
                sum += s.rest_length;
        return sum;
    }

    std::size_t broken_segment_count() const noexcept {
        std::size_t c = 0;
        for (const auto &s : segments)
            if (s.broken)
                ++c;
        return c;
    }

    void step(float dt, physics2d::World *world = nullptr) {
        if (dt <= 0.0f || particles.empty())
            return;
        const int substeps = std::max(1, config.substeps);
        const float h = dt / static_cast<float>(substeps);
        const float alpha_stretch = config.stretch_compliance / (h * h);
        const float alpha_bend = config.bend_compliance / (h * h);
        const float damp = std::clamp(1.0f - config.damping, 0.0f, 1.0f);

        for (int sub = 0; sub < substeps; ++sub) {
            // Predict positions & sync attachments.
            for (auto &p : particles) {
                p.prev_position = p.position;
                if (p.attached_body && p.attached_body->type != physics2d::BodyType::Dynamic) {
                    p.position = p.attached_body->transform.position +
                                 physics2d::rotate(p.local_anchor, physics2d::Rot(p.attached_body->transform.angle));
                    p.velocity = {0.0f, 0.0f};
                    continue;
                }
                if (p.pinned || p.inv_mass <= 0.0f)
                    continue;
                p.velocity = (p.velocity + config.gravity * h) * damp;
                p.position += p.velocity * h;
            }

            // Constraint projection iterations.
            for (int iter = 0; iter < std::max(1, config.constraint_iterations); ++iter) {
                for (std::size_t si = 0; si < segments.size(); ++si) {
                    auto &seg = segments[si];
                    if (seg.broken)
                        continue;
                    auto &pa = particles[seg.a];
                    auto &pb = particles[seg.b];
                    const float wa = pa.pinned ? 0.0f : pa.inv_mass;
                    const float wb = pb.pinned ? 0.0f : pb.inv_mass;
                    const float w_sum = wa + wb;
                    if (w_sum <= 0.0f)
                        continue;
                    const math::Vec2 d = pb.position - pa.position;
                    const float len = d.length();
                    if (len < 1e-6f)
                        continue;
                    const float C = len - seg.rest_length;
                    const float lambda = -C / (w_sum + alpha_stretch);
                    const math::Vec2 corr = (d / len) * lambda;
                    pa.position -= corr * wa;
                    pb.position += corr * wb;
                    const float tension = std::abs(lambda) / (h * h);
                    seg.last_tension = tension;
                    if (config.max_tension > 0.0f && C > 0.0f && tension > config.max_tension) {
                        seg.broken = true;
                        if (on_break)
                            on_break(si, tension);
                    }
                }

                // Bending constraints across adjacent intact segments (i, i+2).
                if (config.bend_compliance > 0.0f && segments.size() >= 2) {
                    for (std::size_t i = 0; i + 1 < segments.size(); ++i) {
                        if (segments[i].broken || segments[i + 1].broken)
                            continue;
                        auto &p0 = particles[segments[i].a];
                        auto &p2 = particles[segments[i + 1].b];
                        const float w0 = p0.pinned ? 0.0f : p0.inv_mass;
                        const float w2 = p2.pinned ? 0.0f : p2.inv_mass;
                        const float w_sum = w0 + w2;
                        if (w_sum <= 0.0f)
                            continue;
                        const float target = segments[i].rest_length + segments[i + 1].rest_length;
                        const math::Vec2 d = p2.position - p0.position;
                        const float len = d.length();
                        if (len < 1e-6f || len >= target)
                            continue;
                        const float C = len - target;
                        const float lambda = -C / (w_sum + alpha_bend);
                        const math::Vec2 corr = (d / len) * lambda;
                        p0.position -= corr * w0;
                        p2.position += corr * w2;
                    }
                }

                // Dynamic body two-way attachment coupling.
                for (auto &p : particles) {
                    if (!p.attached_body || p.attached_body->type != physics2d::BodyType::Dynamic)
                        continue;
                    const math::Vec2 anchor_w = p.attached_body->transform.position +
                                                physics2d::rotate(p.local_anchor, physics2d::Rot(p.attached_body->transform.angle));
                    const math::Vec2 err = anchor_w - p.position;
                    const float wb = p.attached_body->inverse_mass;
                    const float wp = p.inv_mass;
                    const float w_sum = wb + wp;
                    if (w_sum <= 0.0f)
                        continue;
                    p.position += err * (wp / w_sum);
                    const math::Vec2 body_impulse = -err * (1.0f / (w_sum * h));
                    p.attached_body->velocity += body_impulse * wb;
                    p.attached_body->wake();
                }

                // Self collision.
                if (config.self_collision && config.thickness > 0.0f) {
                    const float min_d = 2.0f * config.thickness;
                    const float min_d2 = min_d * min_d;
                    for (std::size_t i = 0; i < particles.size(); ++i) {
                        for (std::size_t j = i + 2; j < particles.size(); ++j) {
                            const math::Vec2 d = particles[j].position - particles[i].position;
                            const float d2 = d.length_squared();
                            if (d2 >= min_d2 || d2 < 1e-10f)
                                continue;
                            const float dist = std::sqrt(d2);
                            const float wi = particles[i].pinned ? 0.0f : particles[i].inv_mass;
                            const float wj = particles[j].pinned ? 0.0f : particles[j].inv_mass;
                            if (wi + wj <= 0.0f)
                                continue;
                            const math::Vec2 corr = (d / dist) * ((min_d - dist) / (wi + wj));
                            particles[i].position -= corr * wi;
                            particles[j].position += corr * wj;
                        }
                    }
                }
            }

            // Optional world collision via circle overlap against static bodies.
            if (config.world_collision && world && config.thickness > 0.0f) {
                for (auto &p : particles) {
                    if (p.pinned || p.inv_mass <= 0.0f)
                        continue;
                    const math::Vec2 ext{config.thickness, config.thickness};
                    auto hits = world->query_aabb({p.position - ext, p.position + ext});
                    for (physics2d::Body *b : hits) {
                        if (!b || b->trigger || b == p.attached_body)
                            continue;
                        const auto ba = physics2d::compute_aabb(b->shape, b->transform);
                        const math::Vec2 closest{
                            std::clamp(p.position.x, ba.min.x, ba.max.x),
                            std::clamp(p.position.y, ba.min.y, ba.max.y),
                        };
                        const math::Vec2 diff = p.position - closest;
                        const float d2 = diff.length_squared();
                        if (d2 < config.thickness * config.thickness) {
                            if (d2 > 1e-8f) {
                                const float d = std::sqrt(d2);
                                p.position = closest + (diff / d) * config.thickness;
                            } else {
                                p.position.y = ba.max.y + config.thickness;
                            }
                        }
                    }
                }
            }

            // Derive velocities.
            for (auto &p : particles) {
                if (p.pinned || p.inv_mass <= 0.0f)
                    continue;
                p.velocity = (p.position - p.prev_position) / h;
            }
        }
    }
};

// XPBD 3D Rope supporting stretch, bending, dynamic body attachments, world collision,
// self-collision, tension breaking, and dynamic reel-in / reel-out.
class Rope3D {
  public:
    struct Particle {
        math::Vec3 position{};
        math::Vec3 prev_position{};
        math::Vec3 velocity{};
        float inv_mass{1.0f};
        bool pinned{false};
        physics3d::Body *attached_body{nullptr};
        math::Vec3 local_anchor{};
    };

    struct Segment {
        std::size_t a{0};
        std::size_t b{0};
        float rest_length{0.25f};
        float last_tension{0.0f};
        bool broken{false};
    };

    struct Config {
        int substeps{4};
        int constraint_iterations{8};
        float stretch_compliance{0.0f};
        float bend_compliance{0.01f};
        float damping{0.01f};
        float thickness{0.05f};
        float max_tension{0.0f};
        bool world_collision{false};
        bool self_collision{false};
        math::Vec3 gravity{0.0f, -9.81f, 0.0f};
    };

    Config config{};
    std::vector<Particle> particles;
    std::vector<Segment> segments;
    std::function<void(std::size_t segment_index, float tension)> on_break;

    static Rope3D create_line(math::Vec3 start, math::Vec3 end, std::size_t segment_count,
                              float total_mass = 1.0f, bool pin_start = true, bool pin_end = false,
                              const Config &cfg = {}) {
        Rope3D rope;
        rope.config = cfg;
        segment_count = std::max<std::size_t>(1, segment_count);
        const std::size_t n = segment_count + 1;
        rope.particles.resize(n);
        rope.segments.reserve(segment_count);
        const float pmass = total_mass / static_cast<float>(n);
        const float inv_m = pmass > 1e-6f ? 1.0f / pmass : 1.0f;
        for (std::size_t i = 0; i < n; ++i) {
            const float t = static_cast<float>(i) / static_cast<float>(segment_count);
            const math::Vec3 p = start + (end - start) * t;
            rope.particles[i].position = p;
            rope.particles[i].prev_position = p;
            rope.particles[i].inv_mass = inv_m;
        }
        if (pin_start) {
            rope.particles.front().pinned = true;
            rope.particles.front().inv_mass = 0.0f;
        }
        if (pin_end) {
            rope.particles.back().pinned = true;
            rope.particles.back().inv_mass = 0.0f;
        }
        const float seg_len = (end - start).length() / static_cast<float>(segment_count);
        for (std::size_t i = 0; i < segment_count; ++i)
            rope.segments.push_back({i, i + 1, seg_len, 0.0f, false});
        return rope;
    }

    void attach(std::size_t particle_index, physics3d::Body &body, math::Vec3 local_anchor = {}) {
        if (particle_index >= particles.size())
            return;
        auto &p = particles[particle_index];
        p.attached_body = &body;
        p.local_anchor = local_anchor;
        p.pinned = (body.type != physics3d::BodyType::Dynamic);
        if (p.pinned)
            p.inv_mass = 0.0f;
    }

    void reel(float delta_length) {
        std::size_t intact = 0;
        for (const auto &s : segments)
            if (!s.broken)
                ++intact;
        if (intact == 0)
            return;
        const float per_seg = delta_length / static_cast<float>(intact);
        for (auto &s : segments)
            if (!s.broken)
                s.rest_length = std::max(0.01f, s.rest_length + per_seg);
    }

    float total_rest_length() const noexcept {
        float sum = 0.0f;
        for (const auto &s : segments)
            if (!s.broken)
                sum += s.rest_length;
        return sum;
    }

    std::size_t broken_segment_count() const noexcept {
        std::size_t c = 0;
        for (const auto &s : segments)
            if (s.broken)
                ++c;
        return c;
    }

    void step(float dt, physics3d::World *world = nullptr) {
        if (dt <= 0.0f || particles.empty())
            return;
        const int substeps = std::max(1, config.substeps);
        const float h = dt / static_cast<float>(substeps);
        const float alpha_stretch = config.stretch_compliance / (h * h);
        const float alpha_bend = config.bend_compliance / (h * h);
        const float damp = std::clamp(1.0f - config.damping, 0.0f, 1.0f);

        for (int sub = 0; sub < substeps; ++sub) {
            for (auto &p : particles) {
                p.prev_position = p.position;
                if (p.attached_body && p.attached_body->type != physics3d::BodyType::Dynamic) {
                    p.position = physics3d::transform_point(p.attached_body->transform, p.local_anchor);
                    p.velocity = {0.0f, 0.0f, 0.0f};
                    continue;
                }
                if (p.pinned || p.inv_mass <= 0.0f)
                    continue;
                p.velocity = (p.velocity + config.gravity * h) * damp;
                p.position += p.velocity * h;
            }

            for (int iter = 0; iter < std::max(1, config.constraint_iterations); ++iter) {
                for (std::size_t si = 0; si < segments.size(); ++si) {
                    auto &seg = segments[si];
                    if (seg.broken)
                        continue;
                    auto &pa = particles[seg.a];
                    auto &pb = particles[seg.b];
                    const float wa = pa.pinned ? 0.0f : pa.inv_mass;
                    const float wb = pb.pinned ? 0.0f : pb.inv_mass;
                    const float w_sum = wa + wb;
                    if (w_sum <= 0.0f)
                        continue;
                    const math::Vec3 d = pb.position - pa.position;
                    const float len = d.length();
                    if (len < 1e-6f)
                        continue;
                    const float C = len - seg.rest_length;
                    const float lambda = -C / (w_sum + alpha_stretch);
                    const math::Vec3 corr = (d / len) * lambda;
                    pa.position -= corr * wa;
                    pb.position += corr * wb;
                    const float tension = std::abs(lambda) / (h * h);
                    seg.last_tension = tension;
                    if (config.max_tension > 0.0f && C > 0.0f && tension > config.max_tension) {
                        seg.broken = true;
                        if (on_break)
                            on_break(si, tension);
                    }
                }

                if (config.bend_compliance > 0.0f && segments.size() >= 2) {
                    for (std::size_t i = 0; i + 1 < segments.size(); ++i) {
                        if (segments[i].broken || segments[i + 1].broken)
                            continue;
                        auto &p0 = particles[segments[i].a];
                        auto &p2 = particles[segments[i + 1].b];
                        const float w0 = p0.pinned ? 0.0f : p0.inv_mass;
                        const float w2 = p2.pinned ? 0.0f : p2.inv_mass;
                        const float w_sum = w0 + w2;
                        if (w_sum <= 0.0f)
                            continue;
                        const float target = segments[i].rest_length + segments[i + 1].rest_length;
                        const math::Vec3 d = p2.position - p0.position;
                        const float len = d.length();
                        if (len < 1e-6f || len >= target)
                            continue;
                        const float C = len - target;
                        const float lambda = -C / (w_sum + alpha_bend);
                        const math::Vec3 corr = (d / len) * lambda;
                        p0.position -= corr * w0;
                        p2.position += corr * w2;
                    }
                }

                for (auto &p : particles) {
                    if (!p.attached_body || p.attached_body->type != physics3d::BodyType::Dynamic)
                        continue;
                    const math::Vec3 anchor_w = physics3d::transform_point(p.attached_body->transform, p.local_anchor);
                    const math::Vec3 err = anchor_w - p.position;
                    const float wb = p.attached_body->inverse_mass;
                    const float wp = p.inv_mass;
                    const float w_sum = wb + wp;
                    if (w_sum <= 0.0f)
                        continue;
                    p.position += err * (wp / w_sum);
                    const math::Vec3 body_impulse = -err * (1.0f / (w_sum * h));
                    p.attached_body->apply_impulse(body_impulse);
                    p.attached_body->wake();
                }

                if (config.self_collision && config.thickness > 0.0f) {
                    const float min_d = 2.0f * config.thickness;
                    const float min_d2 = min_d * min_d;
                    for (std::size_t i = 0; i < particles.size(); ++i) {
                        for (std::size_t j = i + 2; j < particles.size(); ++j) {
                            const math::Vec3 d = particles[j].position - particles[i].position;
                            const float d2 = d.length_squared();
                            if (d2 >= min_d2 || d2 < 1e-10f)
                                continue;
                            const float dist = std::sqrt(d2);
                            const float wi = particles[i].pinned ? 0.0f : particles[i].inv_mass;
                            const float wj = particles[j].pinned ? 0.0f : particles[j].inv_mass;
                            if (wi + wj <= 0.0f)
                                continue;
                            const math::Vec3 corr = (d / dist) * ((min_d - dist) / (wi + wj));
                            particles[i].position -= corr * wi;
                            particles[j].position += corr * wj;
                        }
                    }
                }
            }

            if (config.world_collision && world && config.thickness > 0.0f) {
                for (auto &p : particles) {
                    if (p.pinned || p.inv_mass <= 0.0f)
                        continue;
                    const math::Vec3 ext{config.thickness, config.thickness, config.thickness};
                    auto hits = world->query_aabb({p.position - ext, p.position + ext});
                    for (physics3d::Body *b : hits) {
                        if (!b || b->trigger || b == p.attached_body)
                            continue;
                        const auto ba = physics3d::compute_aabb(b->shape, b->transform);
                        const math::Vec3 closest{
                            std::clamp(p.position.x, ba.min.x, ba.max.x),
                            std::clamp(p.position.y, ba.min.y, ba.max.y),
                            std::clamp(p.position.z, ba.min.z, ba.max.z),
                        };
                        const math::Vec3 diff = p.position - closest;
                        const float d2 = diff.length_squared();
                        if (d2 < config.thickness * config.thickness) {
                            if (d2 > 1e-8f) {
                                const float d = std::sqrt(d2);
                                p.position = closest + (diff / d) * config.thickness;
                            } else {
                                p.position.y = ba.max.y + config.thickness;
                            }
                        }
                    }
                }
            }

            for (auto &p : particles) {
                if (p.pinned || p.inv_mass <= 0.0f)
                    continue;
                p.velocity = (p.position - p.prev_position) / h;
            }
        }
    }
};

} // namespace butter::extensions
