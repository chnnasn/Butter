#pragma once

#include "butter/physics3d/world.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace butter::extensions {

// 3D Ragdoll system: bone-body auto-generation, spherical + cone-twist joint limits,
// bone self-collision filtering, animation-to-physics PD blending (active ragdoll),
// partial kinematic bones, and hit impulse transfer.
class Ragdoll3D {
  public:
    struct BoneDef {
        std::string name;
        int parent{-1};
        math::Vec3 world_position{};
        math::Vec3 joint_anchor{};
        float capsule_radius{0.1f};
        float capsule_half_length{0.15f};
        float mass{5.0f};
        float swing_limit_radians{0.9f};
        float twist_limit_radians{0.5f};
    };

    struct Bone {
        std::string name;
        int parent{-1};
        physics3d::Body *body{nullptr};
        physics3d::BallSocketJoint *joint{nullptr};
        float swing_limit_radians{0.9f};
        float twist_limit_radians{0.5f};
    };

    std::vector<Bone> bones;
    uint32_t collision_layer{2u};

    static Ragdoll3D create_from_defs(physics3d::World &world, const std::vector<BoneDef> &defs,
                                      uint32_t layer = 2u, bool disable_self_collision = true) {
        Ragdoll3D rag;
        rag.collision_layer = layer;
        if (disable_self_collision && layer < 32u)
            world.collision_matrix().disable(layer, layer);

        rag.bones.reserve(defs.size());
        const uint32_t bit = layer < 32u ? (1u << layer) : 1u;
        const uint32_t mask = disable_self_collision ? (~bit) : 0xFFFFFFFFu;

        for (std::size_t i = 0; i < defs.size(); ++i) {
            const auto &d = defs[i];
            physics3d::Body &b = world.create_body()
                                     .dynamic()
                                     .at(d.world_position)
                                     .capsule(d.capsule_radius, d.capsule_half_length)
                                     .mass(d.mass)
                                     .damping(0.25f, 0.35f)
                                     .collision_filter(bit, mask)
                                     .build();
            Bone bone;
            bone.name = d.name;
            bone.parent = d.parent;
            bone.body = &b;
            bone.swing_limit_radians = d.swing_limit_radians;
            bone.twist_limit_radians = d.twist_limit_radians;
            rag.bones.push_back(bone);
        }

        for (std::size_t i = 0; i < defs.size(); ++i) {
            const int parent = defs[i].parent;
            if (parent < 0 || static_cast<std::size_t>(parent) >= rag.bones.size())
                continue;
            physics3d::Body &pb = *rag.bones[static_cast<std::size_t>(parent)].body;
            physics3d::Body &cb = *rag.bones[i].body;
            rag.bones[i].joint = &world.add_ball_socket_joint_at(pb, cb, defs[i].joint_anchor);
            rag.bones[i].joint->collide_connected = false;
        }
        return rag;
    }

    // Builds a standard 10-bone humanoid ragdoll centered at root_pos (pelvis height).
    static Ragdoll3D create_humanoid(physics3d::World &world, math::Vec3 root_pos = {0.0f, 1.2f, 0.0f},
                                     float scale = 1.0f, uint32_t layer = 2u) {
        auto p = [&](float x, float y, float z) {
            return root_pos + math::Vec3{x * scale, y * scale, z * scale};
        };
        std::vector<BoneDef> defs{
            {"pelvis", -1, p(0.0f, 0.0f, 0.0f), p(0.0f, 0.0f, 0.0f), 0.14f * scale, 0.08f * scale, 14.0f, 0.8f, 0.4f},
            {"torso", 0, p(0.0f, 0.34f, 0.0f), p(0.0f, 0.15f, 0.0f), 0.16f * scale, 0.18f * scale, 22.0f, 0.6f, 0.4f},
            {"head", 1, p(0.0f, 0.72f, 0.0f), p(0.0f, 0.56f, 0.0f), 0.11f * scale, 0.04f * scale, 5.0f, 0.7f, 0.5f},
            {"upper_arm_l", 1, p(-0.30f, 0.46f, 0.0f), p(-0.18f, 0.48f, 0.0f), 0.06f * scale, 0.12f * scale, 3.0f, 1.3f, 0.7f},
            {"lower_arm_l", 3, p(-0.56f, 0.46f, 0.0f), p(-0.43f, 0.46f, 0.0f), 0.05f * scale, 0.11f * scale, 2.0f, 1.1f, 0.3f},
            {"upper_arm_r", 1, p(0.30f, 0.46f, 0.0f), p(0.18f, 0.48f, 0.0f), 0.06f * scale, 0.12f * scale, 3.0f, 1.3f, 0.7f},
            {"lower_arm_r", 5, p(0.56f, 0.46f, 0.0f), p(0.43f, 0.46f, 0.0f), 0.05f * scale, 0.11f * scale, 2.0f, 1.1f, 0.3f},
            {"upper_leg_l", 0, p(-0.11f, -0.32f, 0.0f), p(-0.11f, -0.10f, 0.0f), 0.08f * scale, 0.18f * scale, 7.0f, 1.0f, 0.4f},
            {"lower_leg_l", 7, p(-0.11f, -0.74f, 0.0f), p(-0.11f, -0.52f, 0.0f), 0.07f * scale, 0.18f * scale, 5.0f, 1.1f, 0.2f},
            {"upper_leg_r", 0, p(0.11f, -0.32f, 0.0f), p(0.11f, -0.10f, 0.0f), 0.08f * scale, 0.18f * scale, 7.0f, 1.0f, 0.4f},
            {"lower_leg_r", 9, p(0.11f, -0.74f, 0.0f), p(0.11f, -0.52f, 0.0f), 0.07f * scale, 0.18f * scale, 5.0f, 1.1f, 0.2f},
        };
        return create_from_defs(world, defs, layer, true);
    }

    // Enforces cone-twist relative angular limits between each child bone and its parent.
    void enforce_limits(float dt) const {
        if (dt <= 0.0f)
            return;
        for (const auto &b : bones) {
            if (b.parent < 0 || !b.body)
                continue;
            const auto &pb = *bones[static_cast<std::size_t>(b.parent)].body;
            if (b.body->type != physics3d::BodyType::Dynamic)
                continue;
            const math::Quat q_rel = pb.transform.rotation.conjugate() * b.body->transform.rotation;
            const math::Quat q_norm = q_rel.normalized();
            const float w_clamped = std::clamp(std::abs(q_norm.w), 0.0f, 1.0f);
            const float angle = 2.0f * std::acos(w_clamped);
            const float max_angle = std::max(0.05f, b.swing_limit_radians);
            if (angle > max_angle) {
                const float sin_half = std::sqrt(std::max(0.0f, 1.0f - w_clamped * w_clamped));
                if (sin_half > 1e-5f) {
                    const float sign = q_norm.w < 0.0f ? -1.0f : 1.0f;
                    const math::Vec3 axis_local{
                        sign * q_norm.x / sin_half,
                        sign * q_norm.y / sin_half,
                        sign * q_norm.z / sin_half,
                    };
                    const math::Vec3 axis_world = physics3d::quat_rotate(pb.transform.rotation, axis_local);
                    const float excess = angle - max_angle;
                    const float correction_rate = std::min(12.0f, excess / dt);
                    b.body->angular_velocity -= axis_world * (correction_rate * 0.5f);
                }
            }
        }
    }

    // Active ragdoll: drives dynamic bones toward target animation poses via PD control.
    void blend_to_pose(const std::vector<math::Transform> &target_poses,
                       float linear_stiffness, float angular_stiffness,
                       float damping = 0.25f, float blend_weight = 1.0f) const {
        const std::size_t n = std::min(bones.size(), target_poses.size());
        const float w = std::clamp(blend_weight, 0.0f, 1.0f);
        if (w <= 0.0f)
            return;
        for (std::size_t i = 0; i < n; ++i) {
            physics3d::Body *body = bones[i].body;
            if (!body)
                continue;
            const auto &target = target_poses[i];
            if (body->type == physics3d::BodyType::Kinematic) {
                body->transform = target;
                continue;
            }
            if (body->type != physics3d::BodyType::Dynamic)
                continue;
            const math::Vec3 pos_err = target.position - body->transform.position;
            body->apply_force((pos_err * linear_stiffness - body->velocity * damping) * (body->mass * w));

            math::Quat dq = target.rotation * body->transform.rotation.conjugate();
            if (dq.w < 0.0f)
                dq = {-dq.x, -dq.y, -dq.z, -dq.w};
            const math::Vec3 rot_err{dq.x * 2.0f, dq.y * 2.0f, dq.z * 2.0f};
            body->apply_torque((rot_err * angular_stiffness - body->angular_velocity * damping) * w);
            body->wake();
        }
    }

    // Partial ragdoll: switch individual bones between kinematic (animated) and dynamic (simulated).
    void set_bone_kinematic(std::size_t bone_index, bool kinematic) {
        if (bone_index >= bones.size() || !bones[bone_index].body)
            return;
        bones[bone_index].body->type = kinematic ? physics3d::BodyType::Kinematic : physics3d::BodyType::Dynamic;
        if (!kinematic)
            bones[bone_index].body->wake();
    }

    // Applies an impact impulse to a bone and propagates a fraction to its parent for natural hit reaction.
    void apply_hit_impulse(std::size_t bone_index, math::Vec3 impulse, math::Vec3 world_point,
                           float parent_transfer = 0.25f) const {
        if (bone_index >= bones.size() || !bones[bone_index].body)
            return;
        auto *b = bones[bone_index].body;
        if (b->type == physics3d::BodyType::Dynamic) {
            b->apply_impulse(impulse);
            b->apply_torque((world_point - b->center_of_mass()).cross(impulse));
            b->wake();
        }
        const int parent = bones[bone_index].parent;
        if (parent >= 0 && parent_transfer > 0.0f) {
            auto *pb = bones[static_cast<std::size_t>(parent)].body;
            if (pb && pb->type == physics3d::BodyType::Dynamic) {
                pb->apply_impulse(impulse * parent_transfer);
                pb->wake();
            }
        }
    }
};

} // namespace butter::extensions
