#pragma once

// Standalone 3D physics facade with full 2D-parity semantics and zero dependency on physics2d.
#define BUTTER_PHYSICS3D_INCLUDED 1

#include "butter/physics3d/shapes.h"
#include "butter/physics3d/query.h"
#include "butter/physics3d/world.h"
#include "butter/physics3d/constraints.h"
#include "butter/physics3d/character.h"
#include "butter/physics3d/query_ext.h"

namespace butter::physics3d {
using butter::Material;
} // namespace butter::physics3d
