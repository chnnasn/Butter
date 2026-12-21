#pragma once

#include "butter/physics2d/world.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace butter::physics2d {

// Full-featured 2D kinematic Character Controller:
// supports slope limits, step climbing, ground snapping, wall sliding, one-way platforms,
// moving platform following, ceiling detection, penetration recovery, dynamic body pushing,
// and custom gravity / up-direction.
struct CharacterController2D {
    Vec2 position{};
    Capsule capsule{0.35f, 0.45f};
    float skin{0.005f};
    float step_height{0.3f};
    float ground_snap{0.08f};
    float max_slope_radians{0.78539816f}; // 45 deg
    Vec2 up_direction{0.0f, 1.0f};
    float push_strength{1.0f};
    bool enable_penetration_recovery{true};
    bool follow_moving_platforms{true};
    bool drop_through_one_way{false};

    // Optional predicate identifying one-way platform bodies/fixtures.
    std::function<bool(const Body &, const Fixture *)> is_one_way;

    // Platform tracking state from previous move.
    const Body *ground_body{nullptr};
    Vec2 last_ground_position{};

    struct Result {
        Vec2 displacement{};
        Vec2 ground_normal{};
        Vec2 wall_normal{};
        const Body *ground_body{nullptr};
        bool grounded{false};
        bool above{false};
        bool sides{false};
        bool stepped{false};
        bool recovered_penetration{false};
    };

    class Builder;
    static Builder create() noexcept;

    // Attempt to change capsule height (e.g. crouch / stand) checking ceiling clearance.
    bool try_resize(World &world, float new_half_length, const Body *ignore = nullptr,
                    const World::QueryFilter &filter = {}) {
        if (new_half_length < 0.0f)
            return false;
        const float delta = new_half_length - capsule.half_length;
        if (delta <= 0.0f) {
            position += up_direction * delta;
            capsule.half_length = new_half_length;
            return true;
        }
        const Shape test_shape = Capsule{capsule.radius - skin, capsule.half_length};
        const World::QueryFilter solid = [&](const Body &b, const Fixture *f) {
            return !(f ? f->trigger : b.trigger) && (!filter || filter(b, f));
        };
        const auto hit = world.shape_cast(test_shape, {position, 0.0f}, up_direction * (2.0f * delta),
                                          1.0f, ignore, solid);
        if (hit && hit->fraction < 1.0f)
            return false;
        position += up_direction * delta;
        capsule.half_length = new_half_length;
        return true;
    }

    Result move(World &world, Vec2 displacement, const Body *ignore = nullptr,
                const World::QueryFilter &filter = {}) {
        if (!(skin > 0.0f && capsule.radius > skin && capsule.half_length >= 0.0f &&
              step_height >= 0.0f && ground_snap >= 0.0f &&
              max_slope_radians >= 0.0f && max_slope_radians < 1.57079633f))
            throw std::invalid_argument("Invalid 2D character capsule or movement settings");

        const Vec2 up = up_direction.length_squared() > 1e-8f ? up_direction.normalized() : Vec2{0.0f, 1.0f};
        const Vec2 right{up.y, -up.x};
        const float walkable = std::cos(max_slope_radians);
        const Shape shape = Capsule{capsule.radius - skin, capsule.half_length};
        const float capsule_angle = std::atan2(-up.x, up.y);

        // Follow moving platform displacement before player displacement.
        Vec2 platform_delta{};
        if (follow_moving_platforms && ground_body) {
            platform_delta = ground_body->transform.position - last_ground_position;
        }
        const Vec2 start_pos = position;
        Vec2 pos = position;
        Result result{};

        auto is_solid = [&](const Body &b, const Fixture *f, Vec2 motion_dir) -> bool {
            if (f ? f->trigger : b.trigger)
                return false;
            if (filter && !filter(b, f))
                return false;
            if (is_one_way && is_one_way(b, f)) {
                if (drop_through_one_way)
                    return false;
                // Only block one-way platforms when moving against up direction from above.
                if (motion_dir.dot(up) > 1e-4f)
                    return false;
            }
            return true;
        };

        // Optional overlap penetration recovery before sweep.
        if (enable_penetration_recovery) {
            const AABB box = compute_aabb(Capsule{capsule.radius, capsule.half_length}, {pos, capsule_angle});
            const auto candidates = world.query_aabb(box);
            for (Body *other : candidates) {
                if (!other || other == ignore) continue;
                if (!is_solid(*other, nullptr, -up)) continue;
                Contact contact{};
                const Shape full_shape = Capsule{capsule.radius, capsule.half_length};
                if (other->use_default_shape) {
                    if (test(full_shape, {pos, capsule_angle}, other->shape, other->transform, contact) &&
                        contact.penetration > 1e-5f) {
                        pos -= contact.normal * (contact.penetration + skin);
                        result.recovered_penetration = true;
                    }
                } else {
                    for (const auto &fx : other->fixtures) {
                        if (!fx || !is_solid(*other, fx.get(), -up)) continue;
                        if (test(full_shape, {pos, capsule_angle}, fx->shape, fixture_transform(*fx), contact) &&
                            contact.penetration > 1e-5f) {
                            pos -= contact.normal * (contact.penetration + skin);
                            result.recovered_penetration = true;
                        }
                    }
                }
            }
        }

        const Vec2 total_disp = displacement + platform_delta;
        world.query_batch([&](const World::QueryBatch &queries) {
            auto cast = [&](Vec2 from, Vec2 delta) {
                const World::QueryFilter f = [&](const Body &b, const Fixture *fx) {
                    return is_solid(b, fx, delta);
                };
                return queries.shape_cast(shape, {from, capsule_angle}, delta, 1.0f, ignore, f);
            };
            auto travel = [&](const ShapeCastHit &hit, Vec2 delta) {
                const float closing = -hit.normal.dot(delta);
                return closing > 0.0f ? std::max(0.0f, hit.fraction - skin / closing) : 0.0f;
            };

            const Vec2 probe = -up * (ground_snap + 2.0f * skin);
            const auto support = cast(pos, probe);
            const bool on_floor = support && support->normal.dot(up) >= walkable &&
                                  total_disp.dot(up) <= 1e-4f;

            Vec2 remaining = total_disp;
            for (int iter = 0; iter < 5 && remaining.length_squared() > 1e-12f; ++iter) {
                const auto hit = cast(pos, remaining);
                if (!hit) {
                    pos += remaining;
                    break;
                }
                const float frac = travel(*hit, remaining);
                pos += remaining * frac;
                remaining *= (1.0f - frac);
                Vec2 n = hit->normal;
                const float up_dot = n.dot(up);

                // Push dynamic body if enabled.
                if (push_strength > 0.0f && hit->body_index < world.body_count()) {
                    const auto nearby = queries.query_aabb({hit->point - Vec2{0.05f, 0.05f},
                                                            hit->point + Vec2{0.05f, 0.05f}});
                    for (Body *cand : nearby) {
                        if (cand && cand->slot == hit->body_index && cand->type == BodyType::Dynamic &&
                            cand->inverse_mass > 0.0f) {
                            const float closing = -remaining.dot(n);
                            if (closing > 0.0f) {
                                cand->wake();
                                cand->velocity -= n * (closing * push_strength * cand->inverse_mass);
                            }
                            break;
                        }
                    }
                }

                if (up_dot >= walkable) {
                    result.grounded = true;
                    result.ground_normal = n;
                } else if (up_dot < -0.5f) {
                    result.above = true;
                } else {
                    const Vec2 across = right * remaining.dot(right);
                    const Vec2 step_up = up * step_height;
                    const Vec2 step_down = probe - step_up;
                    if (on_floor && step_height > 0.0f && across.length_squared() > 1e-12f &&
                        !cast(pos, step_up) && !cast(pos + step_up, across)) {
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
                    if (up_dot > 0.0f) {
                        const Vec2 horiz = right * n.dot(right);
                        if (horiz.length_squared() > 1e-8f)
                            n = horiz.normalized();
                    }
                }
                const float inward = remaining.dot(n);
                if (inward >= 0.0f)
                    break;
                remaining -= n * inward;
            }

            if (total_disp.dot(up) <= 1e-4f) {
                const auto floor = cast(pos, probe);
                if (floor && floor->normal.dot(up) >= walkable) {
                    result.grounded = true;
                    result.ground_normal = floor->normal;
                    pos += probe * travel(*floor, probe);
                    const auto nearby = queries.query_aabb({floor->point - Vec2{0.05f, 0.05f},
                                                            floor->point + Vec2{0.05f, 0.05f}});
                    for (Body *cand : nearby) {
                        if (cand && cand->slot == floor->body_index) {
                            result.ground_body = cand;
                            break;
                        }
                    }
                } else {
                    result.grounded = false;
                    result.ground_normal = {};
                    result.ground_body = nullptr;
                }
            }
        });

        ground_body = result.ground_body;
        if (ground_body)
            last_ground_position = ground_body->transform.position;

        result.displacement = pos - start_pos;
        position = pos;
        return result;
    }
};

class CharacterController2D::Builder {
  public:
    Builder &at(float x, float y) noexcept { c_.position = {x, y}; return *this; }
    Builder &at(Vec2 p) noexcept { c_.position = p; return *this; }
    Builder &capsule(float radius, float total_height) noexcept {
        const float half_len = std::max(0.0f, 0.5f * total_height - radius);
        c_.capsule = Capsule{radius, half_len};
        return *this;
    }
    Builder &skin(float s) noexcept { c_.skin = s; return *this; }
    Builder &step_height(float h) noexcept { c_.step_height = h; return *this; }
    Builder &ground_snap(float s) noexcept { c_.ground_snap = s; return *this; }
    Builder &max_slope_degrees(float deg) noexcept {
        c_.max_slope_radians = deg * 0.017453292519943295f;
        return *this;
    }
    Builder &max_slope(float rad) noexcept { c_.max_slope_radians = rad; return *this; }
    Builder &up(Vec2 u) noexcept {
        c_.up_direction = u.length_squared() > 1e-8f ? u.normalized() : Vec2{0.0f, 1.0f};
        return *this;
    }
    Builder &push_strength(float s) noexcept { c_.push_strength = s; return *this; }
    CharacterController2D build() const noexcept { return c_; }

  private:
    CharacterController2D c_{};
};

inline CharacterController2D::Builder CharacterController2D::create() noexcept { return {}; }

} // namespace butter::physics2d
