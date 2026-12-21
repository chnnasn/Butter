#pragma once

#include "butter/config.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

#if BUTTER_SIMD_AVX2
#include <immintrin.h>
#elif BUTTER_SIMD_SSE2
#include <emmintrin.h>
#elif BUTTER_SIMD_NEON
#include <arm_neon.h>
#elif BUTTER_SIMD_WASM
#include <wasm_simd128.h>
#endif

namespace butter::math::simd {

inline constexpr std::size_t kWidth = BUTTER_SIMD_WIDTH;

inline constexpr const char *backend_name() noexcept {
#if BUTTER_SIMD_AVX2
    return "AVX2";
#elif BUTTER_SIMD_SSE2
    return "SSE2";
#elif BUTTER_SIMD_NEON
    return "NEON";
#elif BUTTER_SIMD_WASM
    return "WASM-SIMD128";
#else
    return "Scalar";
#endif
}

// ---------------------------------------------------------------------------
// Scalar reference implementation (always available for verification & fallback)
// ---------------------------------------------------------------------------
namespace scalar {

struct alignas(16) Float4 {
    float v[4]{};

    static Float4 splat(float x) noexcept { return {{x, x, x, x}}; }
    static Float4 load(const float *p) noexcept { return {{p[0], p[1], p[2], p[3]}}; }
    void store(float *p) const noexcept {
        p[0] = v[0]; p[1] = v[1]; p[2] = v[2]; p[3] = v[3];
    }
    static Float4 add(Float4 a, Float4 b) noexcept {
        return {{a.v[0] + b.v[0], a.v[1] + b.v[1], a.v[2] + b.v[2], a.v[3] + b.v[3]}};
    }
    static Float4 sub(Float4 a, Float4 b) noexcept {
        return {{a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2], a.v[3] - b.v[3]}};
    }
    static Float4 mul(Float4 a, Float4 b) noexcept {
        return {{a.v[0] * b.v[0], a.v[1] * b.v[1], a.v[2] * b.v[2], a.v[3] * b.v[3]}};
    }
    static Float4 div(Float4 a, Float4 b) noexcept {
        return {{a.v[0] / b.v[0], a.v[1] / b.v[1], a.v[2] / b.v[2], a.v[3] / b.v[3]}};
    }
    static Float4 fmadd(Float4 a, Float4 b, Float4 c) noexcept {
        return add(mul(a, b), c);
    }
    static Float4 min(Float4 a, Float4 b) noexcept {
        return {{std::min(a.v[0], b.v[0]), std::min(a.v[1], b.v[1]),
                 std::min(a.v[2], b.v[2]), std::min(a.v[3], b.v[3])}};
    }
    static Float4 max(Float4 a, Float4 b) noexcept {
        return {{std::max(a.v[0], b.v[0]), std::max(a.v[1], b.v[1]),
                 std::max(a.v[2], b.v[2]), std::max(a.v[3], b.v[3])}};
    }
    static Float4 clamp(Float4 x, Float4 lo, Float4 hi) noexcept {
        return min(max(x, lo), hi);
    }
    static Float4 abs(Float4 a) noexcept {
        return {{std::abs(a.v[0]), std::abs(a.v[1]), std::abs(a.v[2]), std::abs(a.v[3])}};
    }
    static Float4 sqrt(Float4 a) noexcept {
        return {{std::sqrt(a.v[0]), std::sqrt(a.v[1]), std::sqrt(a.v[2]), std::sqrt(a.v[3])}};
    }
    static std::uint32_t cmp_le_mask(Float4 a, Float4 b) noexcept {
        std::uint32_t m = 0;
        for (int i = 0; i < 4; ++i)
            if (a.v[i] <= b.v[i]) m |= (1u << i);
        return m;
    }
    static Float4 select(std::uint32_t mask, Float4 if_true, Float4 if_false) noexcept {
        Float4 r{};
        for (int i = 0; i < 4; ++i)
            r.v[i] = (mask & (1u << i)) ? if_true.v[i] : if_false.v[i];
        return r;
    }
};

inline std::uint32_t aabb2_overlap_4(const float *min_ax, const float *min_ay,
                                     const float *max_ax, const float *max_ay,
                                     const float *min_bx, const float *min_by,
                                     const float *max_bx, const float *max_by) noexcept {
    std::uint32_t mask = 0;
    for (int i = 0; i < 4; ++i) {
        if (min_ax[i] <= max_bx[i] && max_ax[i] >= min_bx[i] &&
            min_ay[i] <= max_by[i] && max_ay[i] >= min_by[i])
            mask |= (1u << i);
    }
    return mask;
}

inline std::uint32_t aabb3_overlap_4(const float *min_ax, const float *min_ay, const float *min_az,
                                     const float *max_ax, const float *max_ay, const float *max_az,
                                     const float *min_bx, const float *min_by, const float *min_bz,
                                     const float *max_bx, const float *max_by, const float *max_bz) noexcept {
    std::uint32_t mask = 0;
    for (int i = 0; i < 4; ++i) {
        if (min_ax[i] <= max_bx[i] && max_ax[i] >= min_bx[i] &&
            min_ay[i] <= max_by[i] && max_ay[i] >= min_by[i] &&
            min_az[i] <= max_bz[i] && max_az[i] >= min_bz[i])
            mask |= (1u << i);
    }
    return mask;
}

inline std::uint32_t circle_overlap_4(const float *ax, const float *ay, const float *ra,
                                      const float *bx, const float *by, const float *rb) noexcept {
    std::uint32_t mask = 0;
    for (int i = 0; i < 4; ++i) {
        const float dx = bx[i] - ax[i];
        const float dy = by[i] - ay[i];
        const float rs = ra[i] + rb[i];
        if (dx * dx + dy * dy <= rs * rs)
            mask |= (1u << i);
    }
    return mask;
}

inline std::uint32_t sphere_overlap_4(const float *ax, const float *ay, const float *az, const float *ra,
                                      const float *bx, const float *by, const float *bz, const float *rb) noexcept {
    std::uint32_t mask = 0;
    for (int i = 0; i < 4; ++i) {
        const float dx = bx[i] - ax[i];
        const float dy = by[i] - ay[i];
        const float dz = bz[i] - az[i];
        const float rs = ra[i] + rb[i];
        if (dx * dx + dy * dy + dz * dz <= rs * rs)
            mask |= (1u << i);
    }
    return mask;
}

inline void integrate_velocities_2d(std::size_t n, float *vx, float *vy,
                                    const float *fx, const float *fy, const float *inv_mass,
                                    float gx, float gy, float dt) noexcept {
    for (std::size_t i = 0; i < n; ++i) {
        const float im = inv_mass[i];
        if (im > 0.0f) {
            vx[i] += (gx + fx[i] * im) * dt;
            vy[i] += (gy + fy[i] * im) * dt;
        }
    }
}

inline void integrate_velocities_3d(std::size_t n, float *vx, float *vy, float *vz,
                                    const float *fx, const float *fy, const float *fz,
                                    const float *inv_mass, float gx, float gy, float gz,
                                    float dt) noexcept {
    for (std::size_t i = 0; i < n; ++i) {
        const float im = inv_mass[i];
        if (im > 0.0f) {
            vx[i] += (gx + fx[i] * im) * dt;
            vy[i] += (gy + fy[i] * im) * dt;
            vz[i] += (gz + fz[i] * im) * dt;
        }
    }
}

} // namespace scalar

// ---------------------------------------------------------------------------
// Hardware-accelerated 4-wide Float4 abstraction
// ---------------------------------------------------------------------------
struct Float4 {
#if BUTTER_SIMD_SSE2
    __m128 reg;
    static Float4 splat(float x) noexcept { return {_mm_set1_ps(x)}; }
    static Float4 load(const float *p) noexcept { return {_mm_loadu_ps(p)}; }
    void store(float *p) const noexcept { _mm_storeu_ps(p, reg); }
    static Float4 add(Float4 a, Float4 b) noexcept { return {_mm_add_ps(a.reg, b.reg)}; }
    static Float4 sub(Float4 a, Float4 b) noexcept { return {_mm_sub_ps(a.reg, b.reg)}; }
    static Float4 mul(Float4 a, Float4 b) noexcept { return {_mm_mul_ps(a.reg, b.reg)}; }
    static Float4 div(Float4 a, Float4 b) noexcept { return {_mm_div_ps(a.reg, b.reg)}; }
    static Float4 fmadd(Float4 a, Float4 b, Float4 c) noexcept {
        return {_mm_add_ps(_mm_mul_ps(a.reg, b.reg), c.reg)};
    }
    static Float4 min(Float4 a, Float4 b) noexcept { return {_mm_min_ps(a.reg, b.reg)}; }
    static Float4 max(Float4 a, Float4 b) noexcept { return {_mm_max_ps(a.reg, b.reg)}; }
    static Float4 clamp(Float4 x, Float4 lo, Float4 hi) noexcept { return min(max(x, lo), hi); }
    static Float4 abs(Float4 a) noexcept {
        const __m128 mask = _mm_castsi128_ps(_mm_set1_epi32(0x7fffffff));
        return {_mm_and_ps(a.reg, mask)};
    }
    static Float4 sqrt(Float4 a) noexcept { return {_mm_sqrt_ps(a.reg)}; }
    static std::uint32_t cmp_le_mask(Float4 a, Float4 b) noexcept {
        return static_cast<std::uint32_t>(_mm_movemask_ps(_mm_cmple_ps(a.reg, b.reg)));
    }
    static Float4 select(std::uint32_t mask, Float4 if_true, Float4 if_false) noexcept {
        const __m128 m = _mm_castsi128_ps(_mm_set_epi32(
            (mask & 8u) ? -1 : 0, (mask & 4u) ? -1 : 0,
            (mask & 2u) ? -1 : 0, (mask & 1u) ? -1 : 0));
        return {_mm_or_ps(_mm_and_ps(m, if_true.reg), _mm_andnot_ps(m, if_false.reg))};
    }
#elif BUTTER_SIMD_NEON
    float32x4_t reg;
    static Float4 splat(float x) noexcept { return {vdupq_n_f32(x)}; }
    static Float4 load(const float *p) noexcept { return {vld1q_f32(p)}; }
    void store(float *p) const noexcept { vst1q_f32(p, reg); }
    static Float4 add(Float4 a, Float4 b) noexcept { return {vaddq_f32(a.reg, b.reg)}; }
    static Float4 sub(Float4 a, Float4 b) noexcept { return {vsubq_f32(a.reg, b.reg)}; }
    static Float4 mul(Float4 a, Float4 b) noexcept { return {vmulq_f32(a.reg, b.reg)}; }
    static Float4 div(Float4 a, Float4 b) noexcept { return {vdivq_f32(a.reg, b.reg)}; }
    static Float4 fmadd(Float4 a, Float4 b, Float4 c) noexcept { return {vmlaq_f32(c.reg, a.reg, b.reg)}; }
    static Float4 min(Float4 a, Float4 b) noexcept { return {vminq_f32(a.reg, b.reg)}; }
    static Float4 max(Float4 a, Float4 b) noexcept { return {vmaxq_f32(a.reg, b.reg)}; }
    static Float4 clamp(Float4 x, Float4 lo, Float4 hi) noexcept { return min(max(x, lo), hi); }
    static Float4 abs(Float4 a) noexcept { return {vabsq_f32(a.reg)}; }
    static Float4 sqrt(Float4 a) noexcept { return {vsqrtq_f32(a.reg)}; }
    static std::uint32_t cmp_le_mask(Float4 a, Float4 b) noexcept {
        alignas(16) std::uint32_t tmp[4];
        vst1q_u32(tmp, vcleq_f32(a.reg, b.reg));
        return (tmp[0] ? 1u : 0u) | (tmp[1] ? 2u : 0u) | (tmp[2] ? 4u : 0u) | (tmp[3] ? 8u : 0u);
    }
    static Float4 select(std::uint32_t mask, Float4 if_true, Float4 if_false) noexcept {
        alignas(16) const std::uint32_t m[4] = {
            (mask & 1u) ? 0xffffffffu : 0u, (mask & 2u) ? 0xffffffffu : 0u,
            (mask & 4u) ? 0xffffffffu : 0u, (mask & 8u) ? 0xffffffffu : 0u};
        return {vbslq_f32(vld1q_u32(m), if_true.reg, if_false.reg)};
    }
#elif BUTTER_SIMD_WASM
    v128_t reg;
    static Float4 splat(float x) noexcept { return {wasm_f32x4_splat(x)}; }
    static Float4 load(const float *p) noexcept { return {wasm_v128_load(p)}; }
    void store(float *p) const noexcept { wasm_v128_store(p, reg); }
    static Float4 add(Float4 a, Float4 b) noexcept { return {wasm_f32x4_add(a.reg, b.reg)}; }
    static Float4 sub(Float4 a, Float4 b) noexcept { return {wasm_f32x4_sub(a.reg, b.reg)}; }
    static Float4 mul(Float4 a, Float4 b) noexcept { return {wasm_f32x4_mul(a.reg, b.reg)}; }
    static Float4 div(Float4 a, Float4 b) noexcept { return {wasm_f32x4_div(a.reg, b.reg)}; }
    static Float4 fmadd(Float4 a, Float4 b, Float4 c) noexcept {
        return {wasm_f32x4_add(wasm_f32x4_mul(a.reg, b.reg), c.reg)};
    }
    static Float4 min(Float4 a, Float4 b) noexcept { return {wasm_f32x4_min(a.reg, b.reg)}; }
    static Float4 max(Float4 a, Float4 b) noexcept { return {wasm_f32x4_max(a.reg, b.reg)}; }
    static Float4 clamp(Float4 x, Float4 lo, Float4 hi) noexcept { return min(max(x, lo), hi); }
    static Float4 abs(Float4 a) noexcept { return {wasm_f32x4_abs(a.reg)}; }
    static Float4 sqrt(Float4 a) noexcept { return {wasm_f32x4_sqrt(a.reg)}; }
    static std::uint32_t cmp_le_mask(Float4 a, Float4 b) noexcept {
        return static_cast<std::uint32_t>(wasm_i32x4_bitmask(wasm_f32x4_le(a.reg, b.reg)));
    }
    static Float4 select(std::uint32_t mask, Float4 if_true, Float4 if_false) noexcept {
        const v128_t m = wasm_i32x4_make(
            (mask & 1u) ? -1 : 0, (mask & 2u) ? -1 : 0,
            (mask & 4u) ? -1 : 0, (mask & 8u) ? -1 : 0);
        return {wasm_v128_bitselect(if_true.reg, if_false.reg, m)};
    }
#else
    scalar::Float4 reg;
    static Float4 splat(float x) noexcept { return {scalar::Float4::splat(x)}; }
    static Float4 load(const float *p) noexcept { return {scalar::Float4::load(p)}; }
    void store(float *p) const noexcept { reg.store(p); }
    static Float4 add(Float4 a, Float4 b) noexcept { return {scalar::Float4::add(a.reg, b.reg)}; }
    static Float4 sub(Float4 a, Float4 b) noexcept { return {scalar::Float4::sub(a.reg, b.reg)}; }
    static Float4 mul(Float4 a, Float4 b) noexcept { return {scalar::Float4::mul(a.reg, b.reg)}; }
    static Float4 div(Float4 a, Float4 b) noexcept { return {scalar::Float4::div(a.reg, b.reg)}; }
    static Float4 fmadd(Float4 a, Float4 b, Float4 c) noexcept {
        return {scalar::Float4::fmadd(a.reg, b.reg, c.reg)};
    }
    static Float4 min(Float4 a, Float4 b) noexcept { return {scalar::Float4::min(a.reg, b.reg)}; }
    static Float4 max(Float4 a, Float4 b) noexcept { return {scalar::Float4::max(a.reg, b.reg)}; }
    static Float4 clamp(Float4 x, Float4 lo, Float4 hi) noexcept {
        return {scalar::Float4::clamp(x.reg, lo.reg, hi.reg)};
    }
    static Float4 abs(Float4 a) noexcept { return {scalar::Float4::abs(a.reg)}; }
    static Float4 sqrt(Float4 a) noexcept { return {scalar::Float4::sqrt(a.reg)}; }
    static std::uint32_t cmp_le_mask(Float4 a, Float4 b) noexcept {
        return scalar::Float4::cmp_le_mask(a.reg, b.reg);
    }
    static Float4 select(std::uint32_t mask, Float4 if_true, Float4 if_false) noexcept {
        return {scalar::Float4::select(mask, if_true.reg, if_false.reg)};
    }
#endif
};

// ---------------------------------------------------------------------------
// Batch geometric & integration kernels (SIMD with scalar tail)
// ---------------------------------------------------------------------------
inline std::uint32_t aabb2_overlap_4(const float *min_ax, const float *min_ay,
                                     const float *max_ax, const float *max_ay,
                                     const float *min_bx, const float *min_by,
                                     const float *max_bx, const float *max_by) noexcept {
    const std::uint32_t m0 = Float4::cmp_le_mask(Float4::load(min_ax), Float4::load(max_bx));
    const std::uint32_t m1 = Float4::cmp_le_mask(Float4::load(min_bx), Float4::load(max_ax));
    const std::uint32_t m2 = Float4::cmp_le_mask(Float4::load(min_ay), Float4::load(max_by));
    const std::uint32_t m3 = Float4::cmp_le_mask(Float4::load(min_by), Float4::load(max_ay));
    return m0 & m1 & m2 & m3;
}

inline std::uint32_t aabb3_overlap_4(const float *min_ax, const float *min_ay, const float *min_az,
                                     const float *max_ax, const float *max_ay, const float *max_az,
                                     const float *min_bx, const float *min_by, const float *min_bz,
                                     const float *max_bx, const float *max_by, const float *max_bz) noexcept {
    const std::uint32_t xy = aabb2_overlap_4(min_ax, min_ay, max_ax, max_ay, min_bx, min_by, max_bx, max_by);
    const std::uint32_t z0 = Float4::cmp_le_mask(Float4::load(min_az), Float4::load(max_bz));
    const std::uint32_t z1 = Float4::cmp_le_mask(Float4::load(min_bz), Float4::load(max_az));
    return xy & z0 & z1;
}

inline std::uint32_t circle_overlap_4(const float *ax, const float *ay, const float *ra,
                                      const float *bx, const float *by, const float *rb) noexcept {
    const Float4 dx = Float4::sub(Float4::load(bx), Float4::load(ax));
    const Float4 dy = Float4::sub(Float4::load(by), Float4::load(ay));
    const Float4 d2 = Float4::add(Float4::mul(dx, dx), Float4::mul(dy, dy));
    const Float4 rs = Float4::add(Float4::load(ra), Float4::load(rb));
    return Float4::cmp_le_mask(d2, Float4::mul(rs, rs));
}

inline std::uint32_t sphere_overlap_4(const float *ax, const float *ay, const float *az, const float *ra,
                                      const float *bx, const float *by, const float *bz, const float *rb) noexcept {
    const Float4 dx = Float4::sub(Float4::load(bx), Float4::load(ax));
    const Float4 dy = Float4::sub(Float4::load(by), Float4::load(ay));
    const Float4 dz = Float4::sub(Float4::load(bz), Float4::load(az));
    const Float4 d2 = Float4::add(Float4::add(Float4::mul(dx, dx), Float4::mul(dy, dy)), Float4::mul(dz, dz));
    const Float4 rs = Float4::add(Float4::load(ra), Float4::load(rb));
    return Float4::cmp_le_mask(d2, Float4::mul(rs, rs));
}

inline void integrate_velocities_2d(std::size_t n, float *vx, float *vy,
                                    const float *fx, const float *fy, const float *inv_mass,
                                    float gx, float gy, float dt) noexcept {
    const Float4 vgx = Float4::splat(gx), vgy = Float4::splat(gy), vdt = Float4::splat(dt);
    const Float4 zero = Float4::splat(0.0f);
    std::size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        const Float4 im = Float4::load(inv_mass + i);
        const std::uint32_t active = Float4::cmp_le_mask(im, zero) ^ 0xfu;
        if (!active) continue;
        const Float4 nvx = Float4::fmadd(Float4::fmadd(Float4::load(fx + i), im, vgx), vdt, Float4::load(vx + i));
        const Float4 nvy = Float4::fmadd(Float4::fmadd(Float4::load(fy + i), im, vgy), vdt, Float4::load(vy + i));
        Float4::select(active, nvx, Float4::load(vx + i)).store(vx + i);
        Float4::select(active, nvy, Float4::load(vy + i)).store(vy + i);
    }
    if (i < n)
        scalar::integrate_velocities_2d(n - i, vx + i, vy + i, fx + i, fy + i, inv_mass + i, gx, gy, dt);
}

inline void integrate_velocities_3d(std::size_t n, float *vx, float *vy, float *vz,
                                    const float *fx, const float *fy, const float *fz,
                                    const float *inv_mass, float gx, float gy, float gz,
                                    float dt) noexcept {
    const Float4 vgx = Float4::splat(gx), vgy = Float4::splat(gy), vgz = Float4::splat(gz);
    const Float4 vdt = Float4::splat(dt), zero = Float4::splat(0.0f);
    std::size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        const Float4 im = Float4::load(inv_mass + i);
        const std::uint32_t active = Float4::cmp_le_mask(im, zero) ^ 0xfu;
        if (!active) continue;
        const Float4 nvx = Float4::fmadd(Float4::fmadd(Float4::load(fx + i), im, vgx), vdt, Float4::load(vx + i));
        const Float4 nvy = Float4::fmadd(Float4::fmadd(Float4::load(fy + i), im, vgy), vdt, Float4::load(vy + i));
        const Float4 nvz = Float4::fmadd(Float4::fmadd(Float4::load(fz + i), im, vgz), vdt, Float4::load(vz + i));
        Float4::select(active, nvx, Float4::load(vx + i)).store(vx + i);
        Float4::select(active, nvy, Float4::load(vy + i)).store(vy + i);
        Float4::select(active, nvz, Float4::load(vz + i)).store(vz + i);
    }
    if (i < n)
        scalar::integrate_velocities_3d(n - i, vx + i, vy + i, vz + i, fx + i, fy + i, fz + i,
                                        inv_mass + i, gx, gy, gz, dt);
}

} // namespace butter::math::simd
