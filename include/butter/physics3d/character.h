#pragma once

#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace butter::physics3d {

// Full-featured 3D kinematic capsule Character Controller.
// Backwards-compatible with the original CharacterController API while adding:
// penetration recovery, moving platform following, dynamic body pushing, crouch/height resize,
// custom gravity/up-axis, ladder/climb assist, character-vs-character resolution, and fluent builder.
struct CharacterController {
    Vec3 position{};
    Capsule capsule{0.35f, 0.55f};
    float skin{0.005f};
    float step_height{0.3f};
    float ground_snap{0.08f};
    float max_slope_radians{0.78539816f};
    Vec3 up_direction{0.0f, 1.0f, 0.0f};
    float push_strength{0.0f};
    bool enable_penetration_recovery{true};
    bool follow_moving_platforms{true};
    bool climbing{false};

    // Previous-step moving platform state.
    const Body *ground_body{nullptr};
    Transform last_ground_transform{};

    struct Result {
        Vec3 displacement{};
        Vec3 ground_normal{};
        Vec3 wall_normal{};
        const Body *ground_body{nullptr};
        bool grounded{}, above{}, sides{}, stepped{};
        bool recovered_penetration{false};
    };

    class Builder;
    static Builder create() noexcept;

    bool try_resize(World &world, float new_half_length, const Body *ignore = nullptr,
                    const World::QueryFilter &filter = {}) {
        if (new_half_length < 0.0f)
            return false;
        const Vec3 up = up_direction.length_squared() > 1e-8f ? up_direction.normalized() : Vec3{0, 1, 0};
        const float delta = new_half_length - capsule.half_length;
        if (delta <= 0.0f) {
            position += up * delta;
            capsule.half_length = new_half_length;
            return true;
        }
        const Shape test_shape = Capsule{capsule.radius - skin, capsule.half_length};
        const World::QueryFilter solid = [&](const Body &b, const Fixture *f) {
            return !(f ? f->trigger : b.trigger) && (!filter || filter(b, f));
        };
        const auto hit = world.shape_cast(test_shape, {position, {}}, up * (2.0f * delta), 1.0f, ignore, solid);
        if (hit && hit->fraction < 1.0f)
            return false;
        position += up * delta;
        capsule.half_length = new_half_length;
        return true;
    }

    static bool resolve_character_pair(CharacterController &a, CharacterController &b) noexcept {
        const float y_min_a = a.position.y - (a.capsule.half_length + a.capsule.radius);
        const float y_max_a = a.position.y + (a.capsule.half_length + a.capsule.radius);
        const float y_min_b = b.position.y - (b.capsule.half_length + b.capsule.radius);
        const float y_max_b = b.position.y + (b.capsule.half_length + b.capsule.radius);
        if (y_max_a < y_min_b || y_max_b < y_min_a)
            return false;
        const Vec3 diff{b.position.x - a.position.x, 0.0f, b.position.z - a.position.z};
        const float r_sum = a.capsule.radius + b.capsule.radius;
        const float d2 = diff.length_squared();
        if (d2 >= r_sum * r_sum)
            return false;
        const float d = std::sqrt(d2);
        const Vec3 n = d > 1e-6f ? diff / d : Vec3{1.0f, 0.0f, 0.0f};
        const float push = 0.5f * (r_sum - d);
        a.position -= n * push;
        b.position += n * push;
        return true;
    }

    Result move(World &world, Vec3 displacement, const Body *ignore = nullptr,
                const World::QueryFilter &filter = {}) {
        if (!(skin > 0 && capsule.radius > skin && capsule.half_length >= 0 &&
              step_height >= 0 && ground_snap >= 0 &&
              max_slope_radians >= 0 && max_slope_radians < 1.57079633f))
            throw std::invalid_argument("Invalid character capsule or movement settings");
        Result result{};
        const Vec3 up = up_direction.length_squared() > 1e-8f ? up_direction.normalized() : Vec3{0, 1, 0};
        const float walkable = std::cos(max_slope_radians);
        const Shape shape = Capsule{capsule.radius - skin, capsule.half_length};
        const World::QueryFilter solid = [&](const Body &b, const Fixture *f) {
            return !(f ? f->trigger : b.trigger) && (!filter || filter(b, f));
        };

        Vec3 platform_delta{};
        if (follow_moving_platforms && ground_body && !climbing) {
            const Vec3 local = inv_transform_point(last_ground_transform, position);
            const Vec3 carried = transform_point(ground_body->transform, local);
            platform_delta = carried - position;
        }

        const Vec3 start_pos = position;
        Vec3 pos = position;

        if (enable_penetration_recovery) {
            const Shape full_shape = capsule;
            const auto overlapping = world.overlap_shape(full_shape, {pos, {}}, solid);
            for (Body *other : overlapping) {
                if (!other || other == ignore) continue;
                auto push_out = [&](const Shape &s, const Transform &t) {
                    const Manifold m = collide(full_shape, {pos, {}}, s, t);
                    if (m.count > 0) {
                        float max_pen = 0.0f;
                        for (int k = 0; k < m.count; ++k)
                            max_pen = std::max(max_pen, m.points[k].penetration);
                        if (max_pen > 1e-5f) {
                            pos -= m.normal * (max_pen + skin);
                            result.recovered_penetration = true;
                        }
                    }
                };
                if (other->use_default_shape) {
                    push_out(other->shape, other->transform);
                } else {
                    for (const auto &fx : other->fixtures)
                        if (fx && solid(*other, fx.get()))
                            push_out(fx->shape, fixture_transform(*fx));
                }
            }
        }

        const Vec3 total_disp = displacement + platform_delta;
        world.query_batch([&](const World::QueryBatch &queries) {
            auto cast = [&](Vec3 start, Vec3 delta) {
                return queries.shape_cast(shape, {start, {}}, delta, 1, ignore, solid);
            };
            auto travel = [&](const ShapeCastHit &hit, Vec3 delta) {
                const float closing = -hit.normal.dot(delta);
                return closing > 0 ? std::max(0.0f, hit.fraction - skin / closing) : 0.0f;
            };
            const Vec3 probe = -up * (ground_snap + 2 * skin);
            const auto support = cast(pos, probe);
            const bool on_floor = !climbing && support && support->normal.dot(up) >= walkable &&
                                  total_disp.dot(up) <= 1e-4f;
            Vec3 remaining = total_disp;
            for (int i = 0; i < 5 && remaining.length_squared() > 1e-12f; ++i) {
                auto hit = cast(pos, remaining);
                if (!hit) {
                    pos += remaining;
                    break;
                }
                const float fraction = travel(*hit, remaining);
                pos += remaining * fraction;
                remaining *= 1 - fraction;
                Vec3 n = hit->normal;

                if (push_strength > 0.0f) {
                    const auto nearby = queries.query_aabb({hit->point - Vec3{0.1f, 0.1f, 0.1f},
                                                            hit->point + Vec3{0.1f, 0.1f, 0.1f}});
                    for (Body *cand : nearby) {
                        if (cand && cand->slot == hit->body_index && cand->type == BodyType::Dynamic &&
                            cand->inverse_mass > 0.0f) {
                            const float closing = -remaining.dot(n);
                            if (closing > 0.0f)
                                cand->apply_impulse(-n * (closing * push_strength));
                            break;
                        }
                    }
                }

                const float up_dot = n.dot(up);
                if (!climbing && up_dot >= walkable) {
                    result.grounded = true;
                    result.ground_normal = n;
                } else if (up_dot < -0.5f) {
                    result.above = true;
                } else {
                    const Vec3 across = remaining - up * remaining.dot(up);
                    const Vec3 step_up = up * step_height;
                    const Vec3 step_down = probe - step_up;
                    if (on_floor && step_height > 0 && across.length_squared() > 1e-12f &&
                        !cast(pos, step_up) && !cast(pos + up * step_height, across)) {
                        const auto landing = cast(pos + step_up + across, step_down);
                        if (landing && landing->normal.dot(up) >= walkable) {
                            pos += step_up + across + step_down * travel(*landing, step_down);
                            result.stepped = result.grounded = true;
                            result.ground_normal = landing->normal;
                            break;
                        }
                    }
                    result.sides = true;
                    result.wall_normal = n;
                    if (!climbing && up_dot > 0) {
                        const Vec3 flat = n - up * up_dot;
                        if (flat.length_squared() > 1e-8f)
                            n = flat.normalized();
                    }
                }
                const float inward = remaining.dot(n);
                if (inward >= 0) break;
                remaining -= n * inward;
            }
            if (!climbing && total_disp.dot(up) <= 1e-4f) {
                const auto floor = cast(pos, probe);
                result.grounded = floor && floor->normal.dot(up) >= walkable;
                result.ground_normal = result.grounded ? floor->normal : Vec3{};
                if (result.grounded) {
                    pos += probe * travel(*floor, probe);
                    const auto nearby = queries.query_aabb({floor->point - Vec3{0.1f, 0.1f, 0.1f},
                                                            floor->point + Vec3{0.1f, 0.1f, 0.1f}});
                    for (Body *cand : nearby) {
                        if (cand && cand->slot == floor->body_index) {
                            result.ground_body = cand;
                            break;
                        }
                    }
                }
            }
        });
        ground_body = result.ground_body;
        if (ground_body)
            last_ground_transform = ground_body->transform;
        result.displacement = pos - start_pos;
        position = pos;
        return result;
    }
};

class CharacterController::Builder {
  public:
    Builder &at(float x, float y, float z) noexcept { c_.position = {x, y, z}; return *this; }
    Builder &at(Vec3 p) noexcept { c_.position = p; return *this; }
    Builder &capsule(float radius, float total_height) noexcept {
        const float half_len = std::max(0.0f, 0.5f * total_height - radius);
        c_.capsule = Capsule{radius, half_len};
        return *this;
    }
    Builder &skin(float s) noexcept { c_.skin = s; return *this; }
    Builder &step_height(float h) noexcept { c_.step_height = h; return *this; }
    Builder &ground_snap(float s) noexcept { c_.ground_snap = s; return *this; }
    Builder &max_slope(float deg_or_rad, bool in_degrees = true) noexcept {
        c_.max_slope_radians = in_degrees ? deg_or_rad * 0.017453292519943295f : deg_or_rad;
        return *this;
    }
    Builder &up(Vec3 u) noexcept {
        c_.up_direction = u.length_squared() > 1e-8f ? u.normalized() : Vec3{0, 1, 0};
        return *this;
    }
    Builder &push_strength(float s) noexcept { c_.push_strength = s; return *this; }
    CharacterController build() const noexcept { return c_; }

  private:
    CharacterController c_{};
};

inline CharacterController::Builder CharacterController::create() noexcept { return {}; }

} // namespace butter::physics3d
