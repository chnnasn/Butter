#pragma once

// 🧈 Butter - Make Physics Smooth Again!
// One header to include them all. Define BUTTER_NO_2D before including to omit
// the 2D engine, or include <butter/physics3d/butter3d.h> / <butter/physics2d/butter2d.h>
// directly for standalone compilation.

#include "butter/physics3d/butter3d.h"

#ifndef BUTTER_NO_2D
#include "butter/physics2d/butter2d.h"
#endif
