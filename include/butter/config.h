#pragma once

// Feature switches for Butter Physics Engine.
// In header-only mode, all translation units in a binary must use identical definitions.

#ifndef BUTTER_ENABLE_2D
#ifdef BUTTER_NO_2D
#define BUTTER_ENABLE_2D 0
#else
#define BUTTER_ENABLE_2D 1
#endif
#endif

#ifndef BUTTER_ENABLE_3D
#define BUTTER_ENABLE_3D 1
#endif

#ifndef BUTTER_ENABLE_SIMD
#define BUTTER_ENABLE_SIMD 1
#endif

#ifndef BUTTER_ENABLE_JOBS
#define BUTTER_ENABLE_JOBS 1
#endif

#ifndef BUTTER_ENABLE_PROFILING
#define BUTTER_ENABLE_PROFILING 1
#endif

#ifndef BUTTER_ENABLE_DEBUG_DRAW
#define BUTTER_ENABLE_DEBUG_DRAW 1
#endif

#ifndef BUTTER_ENABLE_SNAPSHOTS
#define BUTTER_ENABLE_SNAPSHOTS 1
#endif

#ifndef BUTTER_ENABLE_DETERMINISM
#define BUTTER_ENABLE_DETERMINISM 1
#endif

#ifndef BUTTER_ENABLE_EXTENSIONS
#define BUTTER_ENABLE_EXTENSIONS 1
#endif

// Architecture SIMD capability detection
#if BUTTER_ENABLE_SIMD
#if (defined(BUTTER_ENABLE_AVX2) || defined(BUTTER_ENABLE_AVX2_PACKETS)) && defined(__AVX2__)
#define BUTTER_SIMD_AVX2 1
#define BUTTER_SIMD_SSE2 1
#define BUTTER_SIMD_WIDTH 8
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#define BUTTER_SIMD_SSE2 1
#define BUTTER_SIMD_WIDTH 4
#elif defined(__ARM_NEON) || defined(__aarch64__) || defined(_M_ARM64)
#define BUTTER_SIMD_NEON 1
#define BUTTER_SIMD_WIDTH 4
#elif defined(__wasm_simd128__)
#define BUTTER_SIMD_WASM 1
#define BUTTER_SIMD_WIDTH 4
#else
#define BUTTER_SIMD_SCALAR 1
#define BUTTER_SIMD_WIDTH 4
#endif
#else
#define BUTTER_SIMD_SCALAR 1
#define BUTTER_SIMD_WIDTH 4
#endif

#ifndef BUTTER_SIMD_AVX2
#define BUTTER_SIMD_AVX2 0
#endif
#ifndef BUTTER_SIMD_SSE2
#define BUTTER_SIMD_SSE2 0
#endif
#ifndef BUTTER_SIMD_NEON
#define BUTTER_SIMD_NEON 0
#endif
#ifndef BUTTER_SIMD_WASM
#define BUTTER_SIMD_WASM 0
#endif
#ifndef BUTTER_SIMD_SCALAR
#define BUTTER_SIMD_SCALAR 0
#endif
