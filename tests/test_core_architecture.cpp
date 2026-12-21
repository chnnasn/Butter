#include "butter/butter.h"
#include "butter/core/allocator.h"
#include "butter/core/handle.h"
#include "butter/core/object_pool.h"
#include "butter/core/profiler.h"
#include "butter/core/scratch_allocator.h"
#include "butter/core/serialization.h"
#include "butter/core/soa.h"
#include "butter/math/simd/simd.h"
#include <cassert>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

using namespace butter;

namespace {

bool approx(float a, float b, float eps = 1e-5f) { return std::abs(a - b) <= eps; }

void case_version_and_config() {
    assert(BUTTER_VERSION_MAJOR >= 1);
    assert(std::strlen(BUTTER_VERSION_STRING) > 0);
    assert(std::strlen(math::simd::backend_name()) > 0);
}

void case_simd_float4_arithmetic() {
    using namespace math::simd;
    alignas(16) float a[4] = {1.5f, -2.0f, 3.25f, 4.0f};
    alignas(16) float b[4] = {0.5f, 4.0f, -1.25f, 2.0f};
    alignas(16) float out[4] = {};
    const auto va = Float4::load(a);
    const auto vb = Float4::load(b);
    Float4::sub(Float4::fmadd(vb, Float4::splat(2.0f), va), Float4::splat(1.0f)).store(out);
    for (int i = 0; i < 4; ++i)
        assert(approx(out[i], a[i] + b[i] * 2.0f - 1.0f));
}

void case_simd_float4_minmax_clamp() {
    using namespace math::simd;
    alignas(16) float raw[4] = {-5.0f, 0.25f, 3.0f, 10.0f};
    const auto va = Float4::load(raw);
    const auto lo = Float4::splat(0.0f);
    const auto hi = Float4::splat(4.0f);
    alignas(16) float out[4] = {};
    Float4::clamp(va, lo, hi).store(out);
    assert(approx(out[0], 0.0f) && approx(out[1], 0.25f) && approx(out[2], 3.0f) && approx(out[3], 4.0f));
    Float4::abs(va).store(out);
    assert(approx(out[0], 5.0f) && approx(out[3], 10.0f));
}

void case_simd_aabb2_overlap_parity() {
    using namespace math::simd;
    float aminx[4] = {0, 0, 0, 0}, aminy[4] = {0, 0, 0, 0}, amaxx[4] = {2, 2, 2, 2}, amaxy[4] = {2, 2, 2, 2};
    float bminx[4] = {1.0f, 3.0f, -1.0f, 2.0f};
    float bminy[4] = {1.0f, 1.0f, -1.0f, 2.5f};
    float bmaxx[4] = {4.0f, 5.0f, 0.5f, 4.0f};
    float bmaxy[4] = {4.0f, 5.0f, 0.5f, 4.0f};
    const uint32_t m_simd = aabb2_overlap_4(aminx, aminy, amaxx, amaxy, bminx, bminy, bmaxx, bmaxy);
    const uint32_t m_scalar = scalar::aabb2_overlap_4(aminx, aminy, amaxx, amaxy, bminx, bminy, bmaxx, bmaxy);
    assert(m_simd == m_scalar && m_simd == 0b0101u);
}

void case_simd_aabb3_overlap_parity() {
    using namespace math::simd;
    float aminx[4] = {0, 0, 0, 0}, aminy[4] = {0, 0, 0, 0}, aminz[4] = {0, 0, 0, 0};
    float amaxx[4] = {1, 1, 1, 1}, amaxy[4] = {1, 1, 1, 1}, amaxz[4] = {1, 1, 1, 1};
    float bminx[4] = {0.5f, 5.0f, -2.0f, 0.0f};
    float bminy[4] = {0.5f, 0.0f, -2.0f, 0.0f};
    float bminz[4] = {0.5f, 0.0f, -2.0f, 3.0f};
    float bmaxx[4] = {2.0f, 6.0f, 0.5f, 1.0f};
    float bmaxy[4] = {2.0f, 6.0f, 0.5f, 1.0f};
    float bmaxz[4] = {2.0f, 6.0f, 0.5f, 4.0f};
    const uint32_t m_simd = aabb3_overlap_4(aminx, aminy, aminz, amaxx, amaxy, amaxz, bminx, bminy, bminz, bmaxx, bmaxy, bmaxz);
    const uint32_t m_scalar = scalar::aabb3_overlap_4(aminx, aminy, aminz, amaxx, amaxy, amaxz, bminx, bminy, bminz, bmaxx, bmaxy, bmaxz);
    assert(m_simd == m_scalar && m_simd == 0b0101u);
}

void case_simd_circle_overlap_parity() {
    using namespace math::simd;
    float ax[4] = {0, 0, 0, 0}, ay[4] = {0, 0, 0, 0}, ar[4] = {1, 1, 1, 1};
    float bx[4] = {1.0f, 5.0f, 0.0f, -1.5f};
    float by[4] = {0.0f, 0.0f, 1.9f, 0.0f};
    float br[4] = {0.5f, 0.5f, 1.0f, 0.4f};
    const uint32_t m_simd = circle_overlap_4(ax, ay, ar, bx, by, br);
    const uint32_t m_scalar = scalar::circle_overlap_4(ax, ay, ar, bx, by, br);
    assert(m_simd == m_scalar && m_simd == 0b0101u);
}

void case_simd_sphere_overlap_parity() {
    using namespace math::simd;
    float ax[4] = {0, 0, 0, 0}, ay[4] = {0, 0, 0, 0}, az[4] = {0, 0, 0, 0}, ar[4] = {1, 1, 1, 1};
    float bx[4] = {1.0f, 4.0f, 0.0f, 0.0f};
    float by[4] = {0.0f, 0.0f, 1.0f, 0.0f};
    float bz[4] = {0.0f, 0.0f, 0.0f, 3.0f};
    float br[4] = {0.6f, 0.5f, 0.5f, 0.5f};
    const uint32_t m_simd = sphere_overlap_4(ax, ay, az, ar, bx, by, bz, br);
    const uint32_t m_scalar = scalar::sphere_overlap_4(ax, ay, az, ar, bx, by, bz, br);
    assert(m_simd == m_scalar && m_simd == 0b0101u);
}

void case_simd_integrate_2d_parity() {
    using namespace math::simd;
    constexpr std::size_t N = 13;
    std::vector<float> vx1(N, 1.0f), vy1(N, 2.0f), fx(N, 3.0f), fy(N, -1.0f), im(N, 0.5f);
    auto vx2 = vx1, vy2 = vy1;
    integrate_velocities_2d(N, vx1.data(), vy1.data(), fx.data(), fy.data(), im.data(), 0.0f, -9.81f, 0.016f);
    scalar::integrate_velocities_2d(N, vx2.data(), vy2.data(), fx.data(), fy.data(), im.data(), 0.0f, -9.81f, 0.016f);
    for (std::size_t i = 0; i < N; ++i) {
        assert(approx(vx1[i], vx2[i], 1e-6f));
        assert(approx(vy1[i], vy2[i], 1e-6f));
    }
}

void case_simd_integrate_3d_parity() {
    using namespace math::simd;
    constexpr std::size_t N = 15;
    std::vector<float> vx1(N, 1.0f), vy1(N, 2.0f), vz1(N, -0.5f);
    std::vector<float> fx(N, 2.0f), fy(N, 1.0f), fz(N, 3.0f), im(N, 0.25f);
    auto vx2 = vx1, vy2 = vy1, vz2 = vz1;
    integrate_velocities_3d(N, vx1.data(), vy1.data(), vz1.data(), fx.data(), fy.data(), fz.data(), im.data(), 0.0f, -9.81f, 0.0f, 0.016f);
    scalar::integrate_velocities_3d(N, vx2.data(), vy2.data(), vz2.data(), fx.data(), fy.data(), fz.data(), im.data(), 0.0f, -9.81f, 0.0f, 0.016f);
    for (std::size_t i = 0; i < N; ++i) {
        assert(approx(vx1[i], vx2[i], 1e-6f));
        assert(approx(vy1[i], vy2[i], 1e-6f));
        assert(approx(vz1[i], vz2[i], 1e-6f));
    }
}

void case_tracking_allocator_stats() {
    core::TrackingAllocator alloc;
    void *p1 = alloc.allocate(256, 32);
    void *p2 = alloc.allocate(512, 64);
    assert(p1 && p2);
    assert(alloc.stats().total_allocations == 2);
    assert(alloc.stats().live_bytes == 768);
    assert(alloc.stats().peak_bytes == 768);
    alloc.deallocate(p1, 256, 32);
    assert(alloc.stats().live_bytes == 512);
    assert(alloc.stats().peak_bytes == 768);
    alloc.deallocate(p2, 512, 64);
    assert(alloc.stats().live_bytes == 0);
}

void case_object_pool_reuse() {
    struct Node { int a; double b; };
    core::ObjectPool<Node> pool(16);
    Node *n1 = pool.create(1, 2.0);
    Node *n2 = pool.create(3, 4.0);
    assert(pool.live_count() == 2);
    pool.destroy(n1);
    assert(pool.live_count() == 1);
    Node *n3 = pool.create(5, 6.0);
    assert(n3 == n1);
    assert(n3->a == 5 && n3->b == 6.0);
    pool.destroy(n2);
    pool.destroy(n3);
    assert(pool.live_count() == 0);
}

void case_scratch_allocator_zero_alloc() {
    core::ScratchAllocator scratch(4096);
    for (int frame = 0; frame < 50; ++frame) {
        core::ScopedScratchMark mark(scratch);
        auto arr = scratch.allocate_array<int>(128);
        assert(arr.size() == 128);
        arr[0] = frame;
        arr[127] = frame * 2;
        assert(scratch.overflow_count() == 0);
    }
    assert(scratch.used_bytes() == 0);
    assert(scratch.peak_bytes() >= 128 * sizeof(int));
}

void case_frame_allocator_reset() {
    core::FrameAllocator frame(2048);
    auto buf = frame.allocate_array<float>(64);
    assert(buf.size() == 64);
    assert(frame.used_bytes() >= 64 * sizeof(float));
    frame.reset();
    assert(frame.used_bytes() == 0);
}

void case_handle_table_generations() {
    core::HandleTable<core::BodyTag, int> table;
    const auto h1 = table.emplace(42);
    assert(h1.valid() && table.alive(h1) && *table.get(h1) == 42);
    assert(table.erase(h1));
    assert(!table.alive(h1));
    const auto h2 = table.emplace(99);
    assert(h2.index == h1.index);
    assert(h2.generation != h1.generation);
    assert(!table.alive(h1) && table.alive(h2) && *table.get(h2) == 99);
}

void case_soa_bodies_2d_pack_unpack() {
    core::SolverBodies2D soa;
    soa.resize(2);
    soa.position_x = {1.0f, -1.0f};
    soa.position_y = {2.0f, 5.0f};
    soa.velocity_x = {3.0f, 0.0f};
    soa.velocity_y = {4.0f, 0.0f};
    soa.inverse_mass = {1.0f, 1.0f};
    soa.inverse_inertia = {1.0f, 1.0f};
    soa.integrate_velocities_simd(0.0f, -10.0f, 0.1f);
    soa.integrate_positions(0.1f);
    assert(approx(soa.velocity_y[0], 3.0f, 1e-4f));
    assert(approx(soa.velocity_y[1], -1.0f, 1e-4f));
    assert(approx(soa.position_x[0], 1.3f, 1e-4f));
}

void case_soa_bodies_3d_pack_unpack() {
    core::SolverBodies3D soa;
    soa.resize(1);
    soa.position_y[0] = 2.0f;
    soa.velocity_y[0] = 2.0f;
    soa.inverse_mass[0] = 1.0f;
    soa.integrate_velocities_simd(0.0f, -10.0f, 0.0f, 0.1f);
    soa.integrate_positions(0.1f);
    assert(approx(soa.velocity_y[0], 1.0f, 1e-4f));
    assert(approx(soa.position_y[0], 2.1f, 1e-4f));
}

void case_profiler_stats_percentiles() {
    physics2d::World world;
    world.create_body().dynamic().at(0, 5).circle(0.5f).build();
    core::PhysicsProfiler profiler(true, 100);
    for (int i = 1; i <= 100; ++i)
        profiler.record_step(world, static_cast<double>(i));
    const auto sum = profiler.summarize();
    assert(sum.frames == 100);
    assert(sum.p50_ms >= 49.0 && sum.p50_ms <= 51.0);
    assert(sum.p95_ms >= 94.0 && sum.p95_ms <= 96.0);
    assert(sum.p99_ms >= 98.0 && sum.p99_ms <= 100.0);
}

void case_binary_writer_reader_roundtrip() {
    core::BinaryWriter w;
    w.write_u32(0x12345678u);
    w.write_f32(3.14159f);
    w.write_f64(2.718281828);
    w.write_bool(true);
    core::BinaryReader r(w.bytes());
    assert(r.read_u32() == 0x12345678u);
    assert(approx(r.read_f32(), 3.14159f));
    assert(std::abs(r.read_f64() - 2.718281828) < 1e-9);
    assert(r.read_bool());
    assert(r.remaining() == 0);
}

void case_state_hasher_deterministic() {
    core::StateHasher h1, h2;
    h1.mix_u32(42);
    h1.mix_f32(-0.0f);
    h2.mix_u32(42);
    h2.mix_f32(+0.0f);
    assert(h1.value() == h2.value());
}

void case_steady_state_zero_alloc_2d() {
    physics2d::World world;
    world.create_body().static_body().at(0, -1).box(20, 1).build();
    for (int i = 0; i < 12; ++i)
        world.create_body().dynamic().at(-5.0f + i * 0.9f, 2.0f).circle(0.35f).build();
    for (int i = 0; i < 60; ++i)
        world.step(1.0f / 60.0f);
    assert(world.body_sets().static_bodies.size() == 1);
    assert(world.body_count() == 13);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"version_and_config", case_version_and_config},
        {"simd_float4_arithmetic", case_simd_float4_arithmetic},
        {"simd_float4_minmax_clamp", case_simd_float4_minmax_clamp},
        {"simd_aabb2_overlap_parity", case_simd_aabb2_overlap_parity},
        {"simd_aabb3_overlap_parity", case_simd_aabb3_overlap_parity},
        {"simd_circle_overlap_parity", case_simd_circle_overlap_parity},
        {"simd_sphere_overlap_parity", case_simd_sphere_overlap_parity},
        {"simd_integrate_2d_parity", case_simd_integrate_2d_parity},
        {"simd_integrate_3d_parity", case_simd_integrate_3d_parity},
        {"tracking_allocator_stats", case_tracking_allocator_stats},
        {"object_pool_reuse", case_object_pool_reuse},
        {"scratch_allocator_zero_alloc", case_scratch_allocator_zero_alloc},
        {"frame_allocator_reset", case_frame_allocator_reset},
        {"handle_table_generations", case_handle_table_generations},
        {"soa_bodies_2d_pack_unpack", case_soa_bodies_2d_pack_unpack},
        {"soa_bodies_3d_pack_unpack", case_soa_bodies_3d_pack_unpack},
        {"profiler_stats_percentiles", case_profiler_stats_percentiles},
        {"binary_writer_reader_roundtrip", case_binary_writer_reader_roundtrip},
        {"state_hasher_deterministic", case_state_hasher_deterministic},
        {"steady_state_zero_alloc_2d", case_steady_state_zero_alloc_2d},
    };
    int ran = 0;
    for (const auto &c : cases) {
        if (!only.empty() && only != c.name)
            continue;
        c.fn();
        ++ran;
    }
    assert(ran > 0);
    return 0;
}
