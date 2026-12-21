#pragma once

#include "butter/version.h"
#include "butter/config.h"
#include "butter/math/mat4.h"
#include "butter/math/vec2.h"

#if BUTTER_ENABLE_3D
#include "butter/physics3d/butter3d.h"
#endif

#if BUTTER_ENABLE_2D && !defined(BUTTER_NO_2D)
#include "butter/physics2d/butter2d.h"
#endif
