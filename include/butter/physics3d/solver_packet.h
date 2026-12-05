#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

#if defined(BUTTER_ENABLE_AVX2_PACKETS) && defined(__AVX2__)
#include <immintrin.h>
#define BUTTER_3D_SIMD_WIDTH 8
#define BUTTER_3D_NATIVE_PACKET 1
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#define BUTTER_3D_NATIVE_PACKET 1
#define BUTTER_3D_SIMD_WIDTH 4
#else
#define BUTTER_3D_SIMD_WIDTH 4
#endif

namespace butter::physics3d {

inline constexpr std::size_t kPacketWidth = BUTTER_3D_SIMD_WIDTH;

inline std::uint16_t float_to_bf16(float value) {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(value);
    return static_cast<std::uint16_t>(bits >> 16);
}

inline float bf16_to_float(std::uint16_t bits) {
    return std::bit_cast<float>(static_cast<std::uint32_t>(bits) << 16);
}

struct alignas(32) FloatLane {
    float v[kPacketWidth]{};
};

struct alignas(32) Vec3Lane {
    float x[kPacketWidth]{};
    float y[kPacketWidth]{};
    float z[kPacketWidth]{};
};

// Graph-colored 3D contact packet (up to kPacketWidth independent contacts per wave).
// All bodies referenced inside a single packet are pairwise distinct on writable slots,
// enabling branchless SIMD / auto-vectorized inner loops.
struct alignas(32) ContactPacket3D {
    std::size_t lanes{0};
    int point_count{0};
    std::array<std::size_t, kPacketWidth> constraint_index{};
    std::array<std::uint32_t, kPacketWidth> body_a{};
    std::array<std::uint32_t, kPacketWidth> body_b{};

    Vec3Lane normal{};
    Vec3Lane tangent1{};
    Vec3Lane tangent2{};
    FloatLane inv_mass_a{};
    FloatLane inv_mass_b{};
    FloatLane friction{};
    std::array<std::uint16_t, kPacketWidth> compact_friction{};

    // World inverse inertia tensors (symmetric 3x3 -> 6 unique entries per body).
    FloatLane ia00{}, ia01{}, ia02{}, ia11{}, ia12{}, ia22{};
    FloatLane ib00{}, ib01{}, ib02{}, ib11{}, ib12{}, ib22{};

    // Up to 4 contact points per 3D manifold.
    struct alignas(32) PointData {
        Vec3Lane ra{};
        Vec3Lane rb{};
        FloatLane normal_mass{};
        FloatLane t1_mass{};
        FloatLane t2_mass{};
        FloatLane bias{};
        FloatLane normal_impulse{};
        FloatLane t1_impulse{};
        FloatLane t2_impulse{};
        FloatLane mass_scale{};
        FloatLane impulse_scale{};
    };
    PointData points[4]{};
};

#ifdef BUTTER_3D_NATIVE_PACKET
namespace packet_detail {
#if BUTTER_3D_SIMD_WIDTH == 8
using Native = __m256;
inline Native load(const float *p) { return _mm256_loadu_ps(p); }
inline Native splat(float x) { return _mm256_set1_ps(x); }
inline Native add(Native a, Native b) { return _mm256_add_ps(a, b); }
inline Native sub(Native a, Native b) { return _mm256_sub_ps(a, b); }
inline Native mul(Native a, Native b) { return _mm256_mul_ps(a, b); }
inline Native divide(Native a, Native b) { return _mm256_div_ps(a, b); }
inline Native maximum(Native a, Native b) { return _mm256_max_ps(a, b); }
inline Native minimum(Native a, Native b) { return _mm256_min_ps(a, b); }
inline Native root(Native a) { return _mm256_sqrt_ps(a); }
inline void store(float *p, Native value) { _mm256_storeu_ps(p, value); }
#else
using Native = __m128;
inline Native load(const float *p) { return _mm_loadu_ps(p); }
inline Native splat(float x) { return _mm_set1_ps(x); }
inline Native add(Native a, Native b) { return _mm_add_ps(a, b); }
inline Native sub(Native a, Native b) { return _mm_sub_ps(a, b); }
inline Native mul(Native a, Native b) { return _mm_mul_ps(a, b); }
inline Native divide(Native a, Native b) { return _mm_div_ps(a, b); }
inline Native maximum(Native a, Native b) { return _mm_max_ps(a, b); }
inline Native minimum(Native a, Native b) { return _mm_min_ps(a, b); }
inline Native root(Native a) { return _mm_sqrt_ps(a); }
inline void store(float *p, Native value) { _mm_storeu_ps(p, value); }
#endif
struct Triple {
    Native x, y, z;
};
inline Triple load(const Vec3Lane &a) { return {load(a.x), load(a.y), load(a.z)}; }
inline void store(Vec3Lane &a, Triple v) {
    store(a.x, v.x);
    store(a.y, v.y);
    store(a.z, v.z);
}
inline Triple add(Triple a, Triple b) { return {add(a.x, b.x), add(a.y, b.y), add(a.z, b.z)}; }
inline Triple sub(Triple a, Triple b) { return {sub(a.x, b.x), sub(a.y, b.y), sub(a.z, b.z)}; }
inline Triple scale(Triple v, Native s) { return {mul(v.x, s), mul(v.y, s), mul(v.z, s)}; }
inline Native dot(Triple a, Triple b) { return add(add(mul(a.x, b.x), mul(a.y, b.y)), mul(a.z, b.z)); }
inline Triple cross(Triple a, Triple b) {
    return {sub(mul(a.y, b.z), mul(a.z, b.y)), sub(mul(a.z, b.x), mul(a.x, b.z)), sub(mul(a.x, b.y), mul(a.y, b.x))};
}
struct Tensor {
    Native xx, xy, xz, yy, yz, zz;
    Triple apply(Triple v) const { return {dot({xx, xy, xz}, v), dot({xy, yy, yz}, v), dot({xz, yz, zz}, v)}; }
};
inline float solve_points(ContactPacket3D &pkt, Vec3Lane &linear_a, Vec3Lane &angular_a, Vec3Lane &linear_b,
                          Vec3Lane &angular_b, const FloatLane &friction, bool use_bias) {
    Triple va = load(linear_a), wa = load(angular_a), vb = load(linear_b), wb = load(angular_b);
    const Triple n = load(pkt.normal), t1 = load(pkt.tangent1), t2 = load(pkt.tangent2);
    const Native ima = load(pkt.inv_mass_a.v), imb = load(pkt.inv_mass_b.v);
    const Tensor ia{load(pkt.ia00.v), load(pkt.ia01.v), load(pkt.ia02.v),
                    load(pkt.ia11.v), load(pkt.ia12.v), load(pkt.ia22.v)};
    const Tensor ib{load(pkt.ib00.v), load(pkt.ib01.v), load(pkt.ib02.v),
                    load(pkt.ib11.v), load(pkt.ib12.v), load(pkt.ib22.v)};
    const Native zero = splat(0.0f), mu = load(friction.v);
    Native max_change = zero;
    for (int p = 0; p < pkt.point_count; ++p) {
        auto &pt = pkt.points[p];
        const Triple ra = load(pt.ra), rb = load(pt.rb);
        auto relative = [&] { return sub(add(vb, cross(wb, rb)), add(va, cross(wa, ra))); };
        auto apply = [&](Triple impulse) {
            va = sub(va, scale(impulse, ima));
            wa = sub(wa, ia.apply(cross(ra, impulse)));
            vb = add(vb, scale(impulse, imb));
            wb = add(wb, ib.apply(cross(rb, impulse)));
        };
        const Native old = load(pt.normal_impulse.v), bias = use_bias ? load(pt.bias.v) : zero;
        const Native dn = sub(mul(mul(load(pt.normal_mass.v), load(pt.mass_scale.v)), sub(bias, dot(relative(), n))),
                              mul(load(pt.impulse_scale.v), old));
        const Native impulse = maximum(zero, add(old, dn)), change = sub(impulse, old);
        apply(scale(n, change));
        store(pt.normal_impulse.v, impulse);
        max_change = maximum(max_change, mul(maximum(change, sub(zero, change)), add(ima, imb)));

        const Triple rv = relative();
        const Native old1 = load(pt.t1_impulse.v), old2 = load(pt.t2_impulse.v);
        Native j1 = sub(old1, mul(load(pt.t1_mass.v), dot(rv, t1)));
        Native j2 = sub(old2, mul(load(pt.t2_mass.v), dot(rv, t2)));
        const Native length = root(add(mul(j1, j1), mul(j2, j2))), limit = mul(mu, impulse);
        const Native factor = minimum(splat(1.0f), divide(limit, maximum(length, splat(1.0e-12f))));
        j1 = mul(j1, factor);
        j2 = mul(j2, factor);
        apply(add(scale(t1, sub(j1, old1)), scale(t2, sub(j2, old2))));
        store(pt.t1_impulse.v, j1);
        store(pt.t2_impulse.v, j2);
    }
    store(linear_a, va);
    store(angular_a, wa);
    store(linear_b, vb);
    store(angular_b, wb);
    FloatLane change{};
    store(change.v, max_change);
    return pkt.lanes ? *std::max_element(change.v, change.v + pkt.lanes) : 0.0f;
}
} // namespace packet_detail
#endif

// Solve one velocity iteration over a 3D contact packet using flat SolverBody arrays.
template <class SolverBodyArray, bool native = true>
inline float solve_contact_packet_3d(ContactPacket3D &pkt, SolverBodyArray &bodies, bool use_bias,
                                     bool use_compact_friction) {
    float max_delta_v = 0.0f;
    const std::size_t n = pkt.lanes;

    Vec3Lane va{}, wa{}, vb{}, wb{};
    for (std::size_t i = 0; i < n; ++i) {
        const auto &ba = bodies[pkt.body_a[i]];
        const auto &bb = bodies[pkt.body_b[i]];
        va.x[i] = ba.vx; va.y[i] = ba.vy; va.z[i] = ba.vz;
        wa.x[i] = ba.wx; wa.y[i] = ba.wy; wa.z[i] = ba.wz;
        vb.x[i] = bb.vx; vb.y[i] = bb.vy; vb.z[i] = bb.vz;
        wb.x[i] = bb.wx; wb.y[i] = bb.wy; wb.z[i] = bb.wz;
    }

    FloatLane mu{};
    for (std::size_t i = 0; i < n; ++i)
        mu.v[i] = use_compact_friction ? bf16_to_float(pkt.compact_friction[i]) : pkt.friction.v[i];

#ifdef BUTTER_3D_NATIVE_PACKET
    if constexpr (native)
        max_delta_v = packet_detail::solve_points(pkt, va, wa, vb, wb, mu, use_bias);
    else
#endif
    for (int p = 0; p < pkt.point_count; ++p) {
        auto &pt = pkt.points[p];
        for (std::size_t i = 0; i < n; ++i) {
            const float rax = pt.ra.x[i], ray = pt.ra.y[i], raz = pt.ra.z[i];
            const float rbx = pt.rb.x[i], rby = pt.rb.y[i], rbz = pt.rb.z[i];
            const float nx = pkt.normal.x[i], ny = pkt.normal.y[i], nz = pkt.normal.z[i];
            const float t1x = pkt.tangent1.x[i], t1y = pkt.tangent1.y[i], t1z = pkt.tangent1.z[i];
            const float t2x = pkt.tangent2.x[i], t2y = pkt.tangent2.y[i], t2z = pkt.tangent2.z[i];

            const float ima = pkt.inv_mass_a.v[i];
            const float imb = pkt.inv_mass_b.v[i];

            // Relative velocity at contact point: (vb + wb x rb) - (va + wa x ra).
            const float rvx = (vb.x[i] + (wb.y[i] * rbz - wb.z[i] * rby)) -
                              (va.x[i] + (wa.y[i] * raz - wa.z[i] * ray));
            const float rvy = (vb.y[i] + (wb.z[i] * rbx - wb.x[i] * rbz)) -
                              (va.y[i] + (wa.z[i] * rax - wa.x[i] * raz));
            const float rvz = (vb.z[i] + (wb.x[i] * rby - wb.y[i] * rbx)) -
                              (va.z[i] + (wa.x[i] * ray - wa.y[i] * rax));

            // 1. Normal impulse
            const float vn = rvx * nx + rvy * ny + rvz * nz;
            const float bias = use_bias ? pt.bias.v[i] : 0.0f;
            float dn = -pt.normal_mass.v[i] * pt.mass_scale.v[i] * (vn - bias) -
                       pt.impulse_scale.v[i] * pt.normal_impulse.v[i];
            const float old_jn = pt.normal_impulse.v[i];
            const float new_jn = std::max(old_jn + dn, 0.0f);
            dn = new_jn - old_jn;
            pt.normal_impulse.v[i] = new_jn;

            const float pnx = nx * dn, pny = ny * dn, pnz = nz * dn;
            va.x[i] -= pnx * ima; va.y[i] -= pny * ima; va.z[i] -= pnz * ima;
            vb.x[i] += pnx * imb; vb.y[i] += pny * imb; vb.z[i] += pnz * imb;

            const float tax = ray * pnz - raz * pny;
            const float tay = raz * pnx - rax * pnz;
            const float taz = rax * pny - ray * pnx;
            wa.x[i] -= pkt.ia00.v[i] * tax + pkt.ia01.v[i] * tay + pkt.ia02.v[i] * taz;
            wa.y[i] -= pkt.ia01.v[i] * tax + pkt.ia11.v[i] * tay + pkt.ia12.v[i] * taz;
            wa.z[i] -= pkt.ia02.v[i] * tax + pkt.ia12.v[i] * tay + pkt.ia22.v[i] * taz;

            const float tbx = rby * pnz - rbz * pny;
            const float tby = rbz * pnx - rbx * pnz;
            const float tbz = rbx * pny - rby * pnx;
            wb.x[i] += pkt.ib00.v[i] * tbx + pkt.ib01.v[i] * tby + pkt.ib02.v[i] * tbz;
            wb.y[i] += pkt.ib01.v[i] * tbx + pkt.ib11.v[i] * tby + pkt.ib12.v[i] * tbz;
            wb.z[i] += pkt.ib02.v[i] * tbx + pkt.ib12.v[i] * tby + pkt.ib22.v[i] * tbz;

            max_delta_v = std::max(max_delta_v, std::abs(dn) * (ima + imb));

            // 2. Dual-tangent Coulomb friction cone
            const float rvx2 = (vb.x[i] + (wb.y[i] * rbz - wb.z[i] * rby)) -
                               (va.x[i] + (wa.y[i] * raz - wa.z[i] * ray));
            const float rvy2 = (vb.y[i] + (wb.z[i] * rbx - wb.x[i] * rbz)) -
                               (va.y[i] + (wa.z[i] * rax - wa.x[i] * raz));
            const float rvz2 = (vb.z[i] + (wb.x[i] * rby - wb.y[i] * rbx)) -
                               (va.z[i] + (wa.x[i] * ray - wa.y[i] * rax));

            const float vt1 = rvx2 * t1x + rvy2 * t1y + rvz2 * t1z;
            const float vt2 = rvx2 * t2x + rvy2 * t2y + rvz2 * t2z;
            float new_jt1 = pt.t1_impulse.v[i] - pt.t1_mass.v[i] * vt1;
            float new_jt2 = pt.t2_impulse.v[i] - pt.t2_mass.v[i] * vt2;
            const float max_f = mu.v[i] * new_jn;
            const float f_sq = new_jt1 * new_jt1 + new_jt2 * new_jt2;
            if (f_sq > max_f * max_f) {
                const float scale = max_f / std::max(std::sqrt(f_sq), 1.0e-12f);
                new_jt1 *= scale;
                new_jt2 *= scale;
            }
            const float dt1 = new_jt1 - pt.t1_impulse.v[i];
            const float dt2 = new_jt2 - pt.t2_impulse.v[i];
            pt.t1_impulse.v[i] = new_jt1;
            pt.t2_impulse.v[i] = new_jt2;

            const float pfx = t1x * dt1 + t2x * dt2;
            const float pfy = t1y * dt1 + t2y * dt2;
            const float pfz = t1z * dt1 + t2z * dt2;
            va.x[i] -= pfx * ima; va.y[i] -= pfy * ima; va.z[i] -= pfz * ima;
            vb.x[i] += pfx * imb; vb.y[i] += pfy * imb; vb.z[i] += pfz * imb;

            const float tfax = ray * pfz - raz * pfy;
            const float tfay = raz * pfx - rax * pfz;
            const float tfaz = rax * pfy - ray * pfx;
            wa.x[i] -= pkt.ia00.v[i] * tfax + pkt.ia01.v[i] * tfay + pkt.ia02.v[i] * tfaz;
            wa.y[i] -= pkt.ia01.v[i] * tfax + pkt.ia11.v[i] * tfay + pkt.ia12.v[i] * tfaz;
            wa.z[i] -= pkt.ia02.v[i] * tfax + pkt.ia12.v[i] * tfay + pkt.ia22.v[i] * tfaz;

            const float tfbx = rby * pfz - rbz * pfy;
            const float tfby = rbz * pfx - rbx * pfz;
            const float tfbz = rbx * pfy - rby * pfx;
            wb.x[i] += pkt.ib00.v[i] * tfbx + pkt.ib01.v[i] * tfby + pkt.ib02.v[i] * tfbz;
            wb.y[i] += pkt.ib01.v[i] * tfbx + pkt.ib11.v[i] * tfby + pkt.ib12.v[i] * tfbz;
            wb.z[i] += pkt.ib02.v[i] * tfbx + pkt.ib12.v[i] * tfby + pkt.ib22.v[i] * tfbz;
        }
    }

    for (std::size_t i = 0; i < n; ++i) {
        auto &ba = bodies[pkt.body_a[i]];
        auto &bb = bodies[pkt.body_b[i]];
        if (pkt.inv_mass_a.v[i] > 0.0f) {
            ba.vx = va.x[i]; ba.vy = va.y[i]; ba.vz = va.z[i];
            ba.wx = wa.x[i]; ba.wy = wa.y[i]; ba.wz = wa.z[i];
        }
        if (pkt.inv_mass_b.v[i] > 0.0f) {
            bb.vx = vb.x[i]; bb.vy = vb.y[i]; bb.vz = vb.z[i];
            bb.wx = wb.x[i]; bb.wy = wb.y[i]; bb.wz = wb.z[i];
        }
    }
    return max_delta_v;
}

} // namespace butter::physics3d
