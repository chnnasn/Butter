#pragma once

#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace butter::extensions {

enum class WheelQueryMode : uint8_t {
    Raycast = 0,
    ShapeCast = 1,
};

enum class DifferentialType : uint8_t {
    Open = 0,
    LimitedSlip = 1,
    Locked = 2,
};

struct WheelDef {
    math::Vec3 attachment_local{0.0f, -0.2f, 0.0f};
    math::Vec3 suspension_dir_local{0.0f, -1.0f, 0.0f};
    math::Vec3 axle_local{1.0f, 0.0f, 0.0f};
    float rest_length{0.45f};
    float radius{0.35f};
    float stiffness{18000.0f};
    float damping{2200.0f};
    float max_suspension_force{35000.0f};
    float lateral_grip{1.8f};
    float longitudinal_grip{1.4f};
    float drift_factor{0.0f}; // 0 = full grip, 1 = high drift slip
    bool steerable{false};
    bool driven{false};
    bool handbrake{false};
};

struct WheelState {
    bool grounded{false};
    float compression{0.0f};
    float prev_compression{0.0f};
    float suspension_length{0.0f};
    float suspension_force{0.0f};
    float steer_angle{0.0f};
    float spin_angle{0.0f};
    float angular_velocity{0.0f};
    math::Vec3 contact_point{};
    math::Vec3 contact_normal{0.0f, 1.0f, 0.0f};
    const physics3d::Body *ground_body{nullptr};
};

struct AntiRollBar {
    std::size_t left_wheel{0};
    std::size_t right_wheel{1};
    float stiffness{4000.0f};
};

struct TransmissionConfig {
    std::vector<float> gear_ratios{3.2f, 2.1f, 1.5f, 1.1f, 0.85f};
    float reverse_ratio{-3.0f};
    float final_drive{3.4f};
    float shift_up_rpm{6000.0f};
    float shift_down_rpm{2200.0f};
    float idle_rpm{900.0f};
    float max_rpm{7000.0f};
    bool automatic{true};
};

// Stage 1 (Raycast) + Stage 2 (ShapeCast, anti-roll bars, differential, multi-gear transmission)
// 3D vehicle controller operating on a dynamic Butter 3D chassis body.
class RaycastVehicle3D {
  public:
    physics3d::Body *chassis{nullptr};
    WheelQueryMode query_mode{WheelQueryMode::Raycast};
    DifferentialType differential{DifferentialType::LimitedSlip};
    TransmissionConfig transmission{};
    std::vector<WheelDef> wheel_defs;
    std::vector<WheelState> wheel_states;
    std::vector<AntiRollBar> anti_roll_bars;

    float max_engine_torque{450.0f};
    float max_brake_force{9000.0f};
    float max_handbrake_force{14000.0f};
    float max_steer_angle{0.55f};
    float ackermann_factor{0.25f};
    math::Vec3 forward_local{0.0f, 0.0f, 1.0f};

    // Runtime drivetrain state.
    int current_gear{1}; // 1..N forward, -1 reverse, 0 neutral
    float engine_rpm{900.0f};

    // Control inputs.
    float throttle{0.0f};   // [-1, 1]
    float brake{0.0f};      // [0, 1]
    float steer{0.0f};      // [-1, 1]
    bool handbrake{false};

    explicit RaycastVehicle3D(physics3d::Body &chassis_body) : chassis(&chassis_body) {}

    std::size_t add_wheel(const WheelDef &def) {
        wheel_defs.push_back(def);
        WheelState st{};
        st.suspension_length = def.rest_length;
        wheel_states.push_back(st);
        return wheel_defs.size() - 1;
    }

    void add_anti_roll_bar(std::size_t left_wheel, std::size_t right_wheel, float stiffness) {
        anti_roll_bars.push_back({left_wheel, right_wheel, stiffness});
    }

    void set_controls(float throttle_in, float brake_in, float steer_in, bool handbrake_in = false) noexcept {
        throttle = std::clamp(throttle_in, -1.0f, 1.0f);
        brake = std::clamp(brake_in, 0.0f, 1.0f);
        steer = std::clamp(steer_in, -1.0f, 1.0f);
        handbrake = handbrake_in;
    }

    float forward_speed() const noexcept {
        if (!chassis)
            return 0.0f;
        const math::Vec3 fwd = physics3d::quat_rotate(chassis->transform.rotation, forward_local);
        return chassis->velocity.dot(fwd);
    }

    // Convenience helper to configure a standard 4-wheel car on an existing chassis.
    static RaycastVehicle3D create_four_wheel(physics3d::Body &chassis_body,
                                              float half_track = 0.85f,
                                              float half_wheelbase = 1.35f,
                                              float attach_y = -0.25f) {
        RaycastVehicle3D v(chassis_body);
        WheelDef fl{};
        fl.attachment_local = {-half_track, attach_y, half_wheelbase};
        fl.steerable = true;
        fl.driven = false;
        WheelDef fr = fl;
        fr.attachment_local.x = half_track;
        WheelDef rl{};
        rl.attachment_local = {-half_track, attach_y, -half_wheelbase};
        rl.steerable = false;
        rl.driven = true;
        rl.handbrake = true;
        WheelDef rr = rl;
        rr.attachment_local.x = half_track;
        v.add_wheel(fl);
        v.add_wheel(fr);
        v.add_wheel(rl);
        v.add_wheel(rr);
        v.add_anti_roll_bar(0, 1, 3500.0f);
        v.add_anti_roll_bar(2, 3, 3000.0f);
        return v;
    }

    void step(physics3d::World &world, float dt) {
        if (!chassis || chassis->type != physics3d::BodyType::Dynamic || dt <= 0.0f)
            return;

        // Update gear & engine RPM.
        const float speed = forward_speed();
        if (throttle < -0.05f && speed <= 0.5f) {
            current_gear = -1;
        } else if (throttle > 0.05f && current_gear < 1) {
            current_gear = 1;
        }

        const float gear_ratio = (current_gear == -1)
                                     ? transmission.reverse_ratio
                                     : (current_gear >= 1 && static_cast<std::size_t>(current_gear) <= transmission.gear_ratios.size()
                                            ? transmission.gear_ratios[static_cast<std::size_t>(current_gear - 1)]
                                            : 0.0f);

        float avg_driven_radius = 0.35f;
        std::size_t driven_count = 0;
        for (const auto &wd : wheel_defs) {
            if (wd.driven) {
                avg_driven_radius += wd.radius;
                ++driven_count;
            }
        }
        if (driven_count > 0)
            avg_driven_radius = (avg_driven_radius - 0.35f) / static_cast<float>(driven_count);

        const float wheel_omega = std::abs(speed) / std::max(0.05f, avg_driven_radius);
        const float raw_rpm = (wheel_omega * 60.0f / 6.2831853f) * std::abs(gear_ratio) * transmission.final_drive;
        engine_rpm = std::clamp(std::max(transmission.idle_rpm, raw_rpm), transmission.idle_rpm, transmission.max_rpm);

        if (transmission.automatic && current_gear >= 1) {
            if (engine_rpm >= transmission.shift_up_rpm &&
                static_cast<std::size_t>(current_gear) < transmission.gear_ratios.size()) {
                ++current_gear;
            } else if (engine_rpm <= transmission.shift_down_rpm && current_gear > 1) {
                --current_gear;
            }
        }

        const float total_drive_torque =
            std::abs(throttle) * max_engine_torque * std::abs(gear_ratio) * transmission.final_drive *
            (current_gear == -1 ? -1.0f : (throttle >= 0.0f ? 1.0f : -1.0f));

        // 1. Suspension queries.
        for (std::size_t i = 0; i < wheel_defs.size(); ++i) {
            const auto &wd = wheel_defs[i];
            auto &ws = wheel_states[i];
            ws.prev_compression = ws.compression;
            ws.grounded = false;
            ws.ground_body = nullptr;
            ws.suspension_force = 0.0f;

            // Ackermann steering angle.
            float steer_rad = wd.steerable ? (steer * max_steer_angle) : 0.0f;
            if (wd.steerable && std::abs(steer_rad) > 1e-4f) {
                const bool inner = (steer_rad > 0.0f && wd.attachment_local.x > 0.0f) ||
                                   (steer_rad < 0.0f && wd.attachment_local.x < 0.0f);
                steer_rad *= inner ? (1.0f + ackermann_factor) : (1.0f - ackermann_factor * 0.5f);
            }
            ws.steer_angle = steer_rad;

            const math::Vec3 origin = physics3d::transform_point(chassis->transform, wd.attachment_local);
            const math::Vec3 down_w = physics3d::quat_rotate(chassis->transform.rotation, wd.suspension_dir_local).normalized();
            const float max_dist = wd.rest_length + wd.radius;

            const physics3d::World::QueryFilter filter = [&](const physics3d::Body &b, const physics3d::Fixture *f) {
                return &b != chassis && !(f ? f->trigger : b.trigger);
            };

            if (query_mode == WheelQueryMode::ShapeCast) {
                const auto hit = world.shape_cast(physics3d::Sphere{wd.radius}, {origin, {}},
                                                  down_w * wd.rest_length, 1.0f, chassis, filter);
                if (hit && hit->fraction <= 1.0f) {
                    ws.grounded = true;
                    ws.suspension_length = hit->fraction * wd.rest_length;
                    ws.contact_point = hit->point;
                    ws.contact_normal = hit->normal;
                    ws.ground_body = world.body_at(hit->body_index);
                } else {
                    ws.suspension_length = wd.rest_length;
                }
            } else {
                const auto hit = world.raycast(origin, down_w, max_dist, filter);
                if (hit && hit->distance <= max_dist) {
                    ws.grounded = true;
                    ws.suspension_length = std::clamp(hit->distance - wd.radius, 0.0f, wd.rest_length);
                    ws.contact_point = hit->point;
                    ws.contact_normal = hit->normal;
                    ws.ground_body = world.body_at(hit->body_index);
                } else {
                    ws.suspension_length = wd.rest_length;
                }
            }

            if (ws.grounded) {
                ws.compression = std::clamp(wd.rest_length - ws.suspension_length, 0.0f, wd.rest_length);
                const float comp_vel = (ws.compression - ws.prev_compression) / dt;
                ws.suspension_force = std::clamp(
                    wd.stiffness * ws.compression + wd.damping * comp_vel,
                    0.0f, wd.max_suspension_force);
            } else {
                ws.compression = 0.0f;
            }
        }

        // 2. Anti-roll bars.
        std::vector<float> extra_susp(wheel_defs.size(), 0.0f);
        for (const auto &bar : anti_roll_bars) {
            if (bar.left_wheel >= wheel_defs.size() || bar.right_wheel >= wheel_defs.size())
                continue;
            const float travel_l = wheel_states[bar.left_wheel].compression;
            const float travel_r = wheel_states[bar.right_wheel].compression;
            const float arb_force = (travel_l - travel_r) * bar.stiffness;
            if (wheel_states[bar.left_wheel].grounded)
                extra_susp[bar.left_wheel] += arb_force;
            if (wheel_states[bar.right_wheel].grounded)
                extra_susp[bar.right_wheel] -= arb_force;
        }

        // 3. Apply suspension, traction, braking, and lateral tire forces.
        std::size_t grounded_driven = 0;
        for (std::size_t i = 0; i < wheel_defs.size(); ++i)
            if (wheel_defs[i].driven && wheel_states[i].grounded)
                ++grounded_driven;

        for (std::size_t i = 0; i < wheel_defs.size(); ++i) {
            const auto &wd = wheel_defs[i];
            auto &ws = wheel_states[i];
            if (!ws.grounded)
                continue;

            const float normal_load = std::max(0.0f, ws.suspension_force + extra_susp[i]);
            if (normal_load <= 0.0f)
                continue;

            const math::Vec3 up_w = ws.contact_normal.length_squared() > 1e-8f
                                        ? ws.contact_normal.normalized()
                                        : math::Vec3{0.0f, 1.0f, 0.0f};
            const math::Vec3 susp_force_vec = up_w * normal_load;

            // Compute wheel forward & right basis incorporating steering.
            const math::Quat steer_q = math::Quat::from_axis_angle(math::Vec3{0.0f, 1.0f, 0.0f}, ws.steer_angle);
            const math::Quat wheel_q = chassis->transform.rotation * steer_q;
            math::Vec3 wheel_fwd = physics3d::quat_rotate(wheel_q, forward_local);
            wheel_fwd = (wheel_fwd - up_w * wheel_fwd.dot(up_w));
            wheel_fwd = wheel_fwd.length_squared() > 1e-8f ? wheel_fwd.normalized() : math::Vec3{0.0f, 0.0f, 1.0f};
            math::Vec3 wheel_right = up_w.cross(wheel_fwd);
            wheel_right = wheel_right.length_squared() > 1e-8f ? wheel_right.normalized() : math::Vec3{1.0f, 0.0f, 0.0f};

            // Point velocity at wheel contact.
            const math::Vec3 r = ws.contact_point - chassis->transform.position;
            math::Vec3 v_contact = chassis->velocity + chassis->angular_velocity.cross(r);
            if (ws.ground_body)
                v_contact -= ws.ground_body->velocity;

            const float v_long = v_contact.dot(wheel_fwd);
            const float v_lat = v_contact.dot(wheel_right);
            ws.angular_velocity = v_long / std::max(0.05f, wd.radius);
            ws.spin_angle += ws.angular_velocity * dt;

            // Drive force with differential split.
            float drive_force = 0.0f;
            if (wd.driven && grounded_driven > 0) {
                float share = 1.0f / static_cast<float>(grounded_driven);
                if (differential == DifferentialType::LimitedSlip)
                    share = std::clamp(share * 1.15f, 0.0f, 1.0f);
                drive_force = (total_drive_torque * share) / std::max(0.05f, wd.radius);
            }

            // Braking & handbrake.
            float brake_mag = brake * max_brake_force;
            if (handbrake && wd.handbrake)
                brake_mag = std::max(brake_mag, max_handbrake_force);
            float long_force = drive_force;
            if (brake_mag > 0.0f && std::abs(v_long) > 0.02f) {
                const float stop_force = (std::abs(v_long) * chassis->mass) / (dt * static_cast<float>(wheel_defs.size()));
                const float applied_brake = std::min(brake_mag, stop_force);
                long_force -= (v_long > 0.0f ? 1.0f : -1.0f) * applied_brake;
            }

            // Lateral tire force (Pacejka-like saturation + drift factor).
            const float grip_scale = std::max(0.15f, 1.0f - wd.drift_factor * (handbrake && wd.handbrake ? 0.7f : 0.45f));
            const float max_lat = normal_load * wd.lateral_grip * grip_scale;
            const float desired_lat = -v_lat * chassis->mass / (dt * static_cast<float>(wheel_defs.size()) * 2.0f);
            const float lat_force = std::clamp(desired_lat, -max_lat, max_lat);

            const float max_long = normal_load * wd.longitudinal_grip;
            long_force = std::clamp(long_force, -max_long, max_long);

            const math::Vec3 total_force = susp_force_vec + wheel_fwd * long_force + wheel_right * lat_force;
            chassis->apply_force_at_point(total_force, ws.contact_point);
            chassis->wake();
        }
    }
};

} // namespace butter::extensions
