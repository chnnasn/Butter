#pragma once

// Explicit 3D facade — standalone header with zero dependency on physics2d.
// The original namespace butter API remains 100% compatible.
#include "butter/math/vec2.h"
#include "butter/math/vec3.h"
#include "butter/math/mat3.h"
#include "butter/math/mat4.h"
#include "butter/math/quat.h"
#include "butter/math/transform.h"
#include "butter/math/aabb.h"

#include "butter/core/material.h"
#include "butter/core/events.h"

#include "butter/shapes/collider.h"
#include "butter/shapes/sphere.h"
#include "butter/shapes/box.h"
#include "butter/shapes/capsule.h"
#include "butter/shapes/convex.h"
#include "butter/shapes/mesh.h"
#include "butter/shapes/collision_test.h"

#include "butter/core/body.h"
#include "butter/core/body_builder.h"

#include "butter/constraints/joint.h"
#include "butter/constraints/distance.h"
#include "butter/constraints/spring.h"
#include "butter/constraints/hinge.h"

#include "butter/query/raycast.h"
#include "butter/query/overlap.h"

#include "butter/core/world.h"

namespace butter::physics3d {
using math::Vec3;
using math::Quat;
using math::Transform;
using math::AABB;
using Material = butter::Material;
using World = butter::World;
using Body = butter::Body;
using BodyBuilder = butter::BodyBuilder;
using BodyType = butter::BodyType;
using CollisionEvent = butter::CollisionEvent;
using TriggerEvent = butter::TriggerEvent;
using SphereCollider = butter::SphereCollider;
using BoxCollider = butter::BoxCollider;
using CapsuleCollider = butter::CapsuleCollider;
using ConvexCollider = butter::ConvexCollider;
using MeshCollider = butter::MeshCollider;
using ContactInfo = butter::ContactInfo;
}
