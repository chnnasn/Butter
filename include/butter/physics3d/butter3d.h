#pragma once

// Standalone 3D physics facade with full 2D-parity semantics and zero dependency on physics2d.
#define BUTTER_PHYSICS3D_INCLUDED 1

#include "butter/core/events.h"
#include "butter/shapes/collider.h"
#include "butter/shapes/sphere.h"
#include "butter/shapes/box.h"
#include "butter/shapes/capsule.h"
#include "butter/shapes/convex.h"
#include "butter/shapes/mesh.h"
#include "butter/shapes/collision_test.h"

#include "butter/physics3d/shapes.h"
#include "butter/physics3d/query.h"
#include "butter/physics3d/world.h"
#include "butter/physics3d/constraints.h"

namespace butter::physics3d {
// Backward-compatible type aliases previously exported by butter3d.h.
using Material = butter::Material;
using CollisionEvent = butter::CollisionEvent;
using TriggerEvent = butter::TriggerEvent;
using SphereCollider = butter::SphereCollider;
using BoxCollider = butter::BoxCollider;
using CapsuleCollider = butter::CapsuleCollider;
using ConvexCollider = butter::ConvexCollider;
using MeshCollider = butter::MeshCollider;
using ContactInfo = butter::ContactInfo;
} // namespace butter::physics3d
