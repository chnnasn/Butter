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
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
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

// Solve one velocity iteration over a 3D contact packet using flat SolverBody arrays.
template <class SolverBodyArray>
inline float solve_contact_packet_3d(ContactPacket3D &pkt, SolverBodyArray &bodies,
                                     bool use_bias, bool use_compact_friction) {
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
