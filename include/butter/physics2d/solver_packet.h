#pragma once
#include <algorithm>
#include <array>
#if defined(BUTTER_ENABLE_AVX2_PACKETS) && defined(__AVX2__)
#include <immintrin.h>
#define BUTTER_PACKET_OP(name) _mm256_##name
#elif defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#define BUTTER_PACKET_OP(name) _mm_##name
#endif

namespace butter::physics2d::solver_detail {
#if defined(BUTTER_ENABLE_AVX2_PACKETS) && defined(__AVX2__)
inline constexpr unsigned packet_width = 8;
using PacketRegister = __m256;
inline PacketRegister lane_mask(unsigned active) {
    const auto bits = _mm256_set1_epi32(static_cast<int>(active));
    const auto lanes = _mm256_set_epi32(128, 64, 32, 16, 8, 4, 2, 1);
    return _mm256_castsi256_ps(_mm256_cmpeq_epi32(_mm256_and_si256(bits, lanes), lanes));
}
inline PacketRegister ge(PacketRegister a, PacketRegister b) { return _mm256_cmp_ps(a, b, _CMP_GE_OQ); }
inline PacketRegister le(PacketRegister a, PacketRegister b) { return _mm256_cmp_ps(a, b, _CMP_LE_OQ); }
inline PacketRegister gt(PacketRegister a, PacketRegister b) { return _mm256_cmp_ps(a, b, _CMP_GT_OQ); }
#else
inline constexpr unsigned packet_width = 4;
#ifdef BUTTER_PACKET_OP
using PacketRegister = __m128;
inline PacketRegister lane_mask(unsigned active) {
    const auto bits = _mm_set1_epi32(static_cast<int>(active));
    const auto lanes = _mm_set_epi32(8, 4, 2, 1);
    return _mm_castsi128_ps(_mm_cmpeq_epi32(_mm_and_si128(bits, lanes), lanes));
}
inline PacketRegister ge(PacketRegister a, PacketRegister b) { return _mm_cmpge_ps(a,b); }
inline PacketRegister le(PacketRegister a, PacketRegister b) { return _mm_cmple_ps(a,b); }
inline PacketRegister gt(PacketRegister a, PacketRegister b) { return _mm_cmpgt_ps(a,b); }
#endif
#endif
inline constexpr unsigned packet_mask = (1u << packet_width) - 1;
using Lanes = std::array<float, packet_width>;

#ifdef BUTTER_PACKET_OP
namespace native {
inline PacketRegister add(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(add_ps)(a, b); }
inline PacketRegister and_(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(and_ps)(a, b); }
inline PacketRegister andnot(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(andnot_ps)(a, b); }
inline PacketRegister loadu(const float *p) { return BUTTER_PACKET_OP(loadu_ps)(p); }
inline PacketRegister max(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(max_ps)(a, b); }
inline PacketRegister min(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(min_ps)(a, b); }
inline int movemask(PacketRegister a) { return BUTTER_PACKET_OP(movemask_ps)(a); }
inline PacketRegister mul(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(mul_ps)(a, b); }
inline PacketRegister or_(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(or_ps)(a, b); }
inline PacketRegister set1(float x) { return BUTTER_PACKET_OP(set1_ps)(x); }
inline PacketRegister setzero() { return BUTTER_PACKET_OP(setzero_ps)(); }
inline void storeu(float *p, PacketRegister a) { return BUTTER_PACKET_OP(storeu_ps)(p, a); }
inline PacketRegister sub(PacketRegister a, PacketRegister b) { return BUTTER_PACKET_OP(sub_ps)(a, b); }
}
#endif
inline Lanes add(const Lanes &a, const Lanes &b) {
    Lanes result;
#ifdef BUTTER_PACKET_OP
    native::storeu(result.data(), native::add(native::loadu(a.data()), native::loadu(b.data())));
#else
    for (unsigned i = 0; i < packet_width; ++i) result[i] = a[i] + b[i];
#endif
    return result;
}
inline Lanes sub(const Lanes &a, const Lanes &b) {
    Lanes result;
#ifdef BUTTER_PACKET_OP
    native::storeu(result.data(), native::sub(native::loadu(a.data()), native::loadu(b.data())));
#else
    for (unsigned i = 0; i < packet_width; ++i) result[i] = a[i] - b[i];
#endif
    return result;
}
inline Lanes mul(const Lanes &a, const Lanes &b) {
    Lanes result;
#ifdef BUTTER_PACKET_OP
    native::storeu(result.data(), native::mul(native::loadu(a.data()), native::loadu(b.data())));
#else
    for (unsigned i = 0; i < packet_width; ++i) result[i] = a[i] * b[i];
#endif
    return result;
}
// Select the new value in active lanes. Partial masks occur only for
// mixed manifolds or when a two-point block needs a scalar point solve.
inline Lanes select_lanes(unsigned active, const Lanes &yes, const Lanes &no) {
    if (active == packet_mask) return yes;
    Lanes result;
#ifdef BUTTER_PACKET_OP
    const auto mask = lane_mask(active);
    native::storeu(result.data(), native::or_(native::and_(mask, native::loadu(yes.data())),
                                           native::andnot(mask, native::loadu(no.data()))));
#else
    for (unsigned i = 0; i < packet_width; ++i) result[i] = active & (1u << i) ? yes[i] : no[i];
#endif
    return result;
}
// Independent constraints. Callers must guarantee that no writable body
// is shared by lanes. Unsupported architectures retain the same scalar math.
//
// `inv_mass` is the reciprocal of the effective mass, precomputed by the
// caller: a sweep multiplies by it on every visit, and the divide it replaces
// is what the packet would otherwise spend its lanes on.
inline Lanes normal_packet(const Lanes &previous, const Lanes &target, const Lanes &speed,
                           const Lanes &bias, const Lanes &inv_mass, float scale, float impulse_scale) {
    Lanes result;
#ifdef BUTTER_PACKET_OP
    auto delta = native::mul(native::mul(native::set1(scale),
        native::sub(native::sub(native::loadu(target.data()), native::loadu(speed.data())),
                   native::loadu(bias.data()))), native::loadu(inv_mass.data()));
    auto old = native::loadu(previous.data());
    delta = native::sub(delta, native::mul(native::set1(impulse_scale), old));
    native::storeu(result.data(), native::max(native::setzero(), native::add(old, delta)));
#else
    for (unsigned i=0;i<packet_width;++i) {
        const float delta = scale * (target[i]-speed[i]-bias[i])*inv_mass[i] - impulse_scale*previous[i];
        result[i] = std::max(0.0f, previous[i] + delta);
    }
#endif
    return result;
}
// The two contact points share a body pair. Each lane solves its own 2x2
// complementarity problem. A cleared bit requests the scalar point fallback.
struct NormalBlock {
    Lanes k00{}, k11{}, k01{}, inv_det{}, inv00{}, inv11{};
};
struct BlockSolution {
    Lanes first{}, second{};
    unsigned solved{};
};
inline BlockSolution two_point_normal_packet(const NormalBlock &k, const Lanes &old0,
                                            const Lanes &old1, const Lanes &rhs0,
                                            const Lanes &rhs1) {
    BlockSolution result;
#ifdef BUTTER_PACKET_OP
    const auto load = [](const Lanes &x) { return native::loadu(x.data()); };
    const auto select = [](PacketRegister mask, PacketRegister yes, PacketRegister no) {
        return native::or_(native::and_(mask, yes), native::andnot(mask, no));
    };
    const auto a = load(old0), b = load(old1), u = load(rhs0), v = load(rhs1);
    const auto aa = load(k.k00), bb = load(k.k11), ab = load(k.k01), inv = load(k.inv_det);
    const auto zero = native::setzero();
    auto x = native::add(a, native::mul(native::sub(native::mul(bb,u), native::mul(ab,v)), inv));
    auto y = native::add(b, native::mul(native::sub(native::mul(aa,v), native::mul(ab,u)), inv));
    auto valid = native::and_(ge(x,zero), ge(y,zero));
    if (native::movemask(valid) != packet_mask) {
        const auto r0 = native::add(u, native::add(native::mul(aa,a), native::mul(ab,b)));
        const auto r1 = native::add(v, native::add(native::mul(ab,a), native::mul(bb,b)));
        const auto first = native::mul(r0, load(k.inv00));
        const auto second = native::mul(r1, load(k.inv11));
        auto single = native::andnot(valid, native::and_(ge(first,zero),
                                                      ge(native::mul(ab,first),r1)));
        x = select(single, first, x);
        y = select(single, zero, y);
        valid = native::or_(valid, single);
        single = native::andnot(valid, native::and_(ge(second,zero),
                                                 ge(native::mul(ab,second),r0)));
        x = select(single, zero, x);
        y = select(single, second, y);
        valid = native::or_(valid, single);
        const auto open = native::andnot(valid, native::and_(le(r0,zero), le(r1,zero)));
        x = native::andnot(open, x);
        y = native::andnot(open, y);
        valid = native::or_(valid, open);
    }
    result.solved = unsigned(native::movemask(native::and_(valid, gt(inv, zero))));
    native::storeu(result.first.data(), x);
    native::storeu(result.second.data(), y);
#else
    for (unsigned i = 0; i < packet_width; ++i) {
        if (k.inv_det[i] <= 0) continue;
        float x = old0[i] + (k.k11[i]*rhs0[i] - k.k01[i]*rhs1[i])*k.inv_det[i];
        float y = old1[i] + (k.k00[i]*rhs1[i] - k.k01[i]*rhs0[i])*k.inv_det[i];
        if (!(x >= 0 && y >= 0)) {
            const float r0 = rhs0[i] + (k.k00[i]*old0[i] + k.k01[i]*old1[i]);
            const float r1 = rhs1[i] + (k.k01[i]*old0[i] + k.k11[i]*old1[i]);
            x = r0*k.inv00[i];
            y = 0;
            if (!(x >= 0 && k.k01[i]*x >= r1)) {
                x = 0;
                y = r1*k.inv11[i];
                if (!(y >= 0 && k.k01[i]*y >= r0)) {
                    if (!(r0 <= 0 && r1 <= 0)) continue;
                    y = 0;
                }
            }
        }
        result.first[i] = x;
        result.second[i] = y;
        result.solved |= 1u << i;
    }
#endif
    return result;
}
inline Lanes friction_packet(const Lanes &previous, const Lanes &speed, const Lanes &inv_mass,
                             const Lanes &limit) {
    Lanes result;
#ifdef BUTTER_PACKET_OP
    auto value = native::sub(native::loadu(previous.data()),
                           native::mul(native::loadu(speed.data()), native::loadu(inv_mass.data())));
    auto upper = native::loadu(limit.data());
    native::storeu(result.data(), native::min(upper, native::max(native::sub(native::setzero(),upper),value)));
#else
    for (unsigned i=0;i<packet_width;++i) result[i]=std::clamp(previous[i]-speed[i]*inv_mass[i],-limit[i],limit[i]);
#endif
    return result;
}
}

#ifdef BUTTER_PACKET_OP
#undef BUTTER_PACKET_OP
#endif
