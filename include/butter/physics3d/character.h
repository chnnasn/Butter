#pragma once

#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace butter::physics3d {

// A virtual Y-up capsule. The caller owns velocity, gravity and jump policy.
// Move from a non-penetrating center before stepping the rigid-body world.
struct CharacterController {
    Vec3 position{};
    Capsule capsule{0.35f, 0.55f};
    float skin{0.005f};
    float step_height{0.3f};
    float ground_snap{0.08f};
    float max_slope_radians{0.78539816f};

    struct Result {
        Vec3 displacement{};
        Vec3 ground_normal{};
        bool grounded{}, above{}, sides{}, stepped{};
    };

    Result move(World &world, Vec3 displacement, const Body *ignore = nullptr,
                const World::QueryFilter &filter = {}) {
        if (!(skin > 0 && capsule.radius > skin && capsule.half_length >= 0 &&
              step_height >= 0 && ground_snap >= 0 &&
              max_slope_radians >= 0 && max_slope_radians < 1.57079633f))
            throw std::invalid_argument("Invalid character capsule or movement settings");
        Result result;
        const float walkable = std::cos(max_slope_radians);
        const Shape shape = Capsule{capsule.radius - skin, capsule.half_length};
        const World::QueryFilter solid = [&](const Body &b, const Fixture *f) {
            return !(f ? f->trigger : b.trigger) && (!filter || filter(b, f));
        };
        Vec3 pos = position;
        world.query_batch([&](const World::QueryBatch &queries) {
            auto cast = [&](Vec3 start, Vec3 delta) {
                return queries.shape_cast(shape, {start, {}}, delta, 1, ignore, solid);
            };
            // Back off along the path by the skin measured along the normal.
            auto travel = [&](const ShapeCastHit &hit, Vec3 delta) {
                const float closing = -hit.normal.dot(delta);
                return closing > 0 ? std::max(0.0f, hit.fraction - skin / closing) : 0.0f;
            };
            const Vec3 probe{0, -(ground_snap + 2 * skin), 0};
            const auto support = cast(pos, probe);
            const bool on_floor = support && support->normal.y >= walkable && displacement.y <= 0;
            Vec3 remaining = displacement;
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
                if (n.y >= walkable) {
                    result.grounded = true;
                    result.ground_normal = n;
                } else if (n.y < -0.5f) {
                    result.above = true;
                } else {
                    const Vec3 across{remaining.x, 0, remaining.z};
                    const Vec3 up{0, step_height, 0};
                    const Vec3 down = probe - up;
                    // A step requires clearance on both legs and a walkable landing.
                    if (on_floor && step_height > 0 && across.length_squared() > 1e-12f &&
                        !cast(pos, up) && !cast(pos + up, across)) {
                        const auto landing = cast(pos + up + across, down);
                        if (landing && landing->normal.y >= walkable) {
                            pos += up + across + down * travel(*landing, down);
                            result.stepped = result.grounded = true;
                            result.ground_normal = landing->normal;
                            break;
                        }
                    }
                    result.sides = true;
                    // Horizontal input must not propel the capsule up a steep slope.
                    if (n.y > 0) n = Vec3{n.x, 0, n.z}.normalized();
                }
                const float inward = remaining.dot(n);
                if (inward >= 0) break;
                remaining -= n * inward;
            }
            if (displacement.y <= 0) {
                const auto floor = cast(pos, probe);
                result.grounded = floor && floor->normal.y >= walkable;
                result.ground_normal = result.grounded ? floor->normal : Vec3{};
                if (result.grounded) pos += probe * travel(*floor, probe);
            }
        });
        result.displacement = pos - position;
        position = pos;
        return result;
    }
};

} // namespace butter::physics3d
