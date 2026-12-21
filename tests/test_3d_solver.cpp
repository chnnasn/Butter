#include <array>
#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <new>

using namespace butter::physics3d;

static std::size_t allocation_count;
void *operator new(std::size_t bytes) {
    if (void *p = std::malloc(bytes ? bytes : 1)) {
        ++allocation_count;
        return p;
    }
    throw std::bad_alloc();
}
void operator delete(void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }

static void test_mesh_sweep_allocations() {
    const Shape mesh = Mesh{{{-2,0,-2},{2,0,-2},{2,0,2},{-2,0,2}}, {{0,2,1},{0,3,2}}};
    const Shape sphere = Sphere{0.2f};
    const ShapeSweep projectile{&sphere,{{0,1,0},{}},{{0,-1,0},{}},0.2f};
    const ShapeSweep terrain{&mesh,{},{},3.0f};
    const auto before = allocation_count;
    const auto hit = sweep_shapes(projectile, terrain);
    assert(hit.hit && std::abs(hit.fraction - 0.4f) < 0.002f);
    assert(allocation_count == before);
}

static void test_awake_stack_allocations() {
    World world(World::Config::game_default());
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    Body &base = world.create_body().at(0, 0.49f, 0).box(0.5f, 0.5f, 0.5f).build();
    Body &top = world.create_body().at(0, 1.48f, 0).box(0.5f, 0.5f, 0.5f).build();
    auto step = [&] { base.wake(); top.wake(); world.step(); };
    for (int i = 0; i < 60; ++i) step();
    const auto before = allocation_count;
    for (int i = 0; i < 240; ++i) step();
    assert(allocation_count == before);
    assert(world.step_statistics().active_constraints == 2 && !top.sleeping);
}

struct Velocity {
    float vx, vy, vz, wx, wy, wz;
};
static void test_packet_parity() {
    for (std::size_t lanes = 1; lanes <= kPacketWidth; ++lanes) {
        ContactPacket3D packet{};
        std::array<Velocity, kPacketWidth * 2> bodies{};
        packet.lanes = lanes;
        packet.point_count = 2;
        for (std::size_t i = 0; i < lanes; ++i) {
            packet.body_a[i] = static_cast<std::uint32_t>(2 * i);
            packet.body_b[i] = static_cast<std::uint32_t>(2 * i + 1);
            bodies[2 * i] = {float(i) - 2, 2.0f, 4.0f, 0.1f, 0.5f, 0.3f};
            bodies[2 * i + 1] = {-2, -2, 3, 0.8f, -0.3f, 0.1f};
            packet.normal.y[i] = packet.tangent1.x[i] = packet.tangent2.z[i] = 1;
            packet.inv_mass_a.v[i] = packet.inv_mass_b.v[i] = 1;
            packet.ia00.v[i] = packet.ib00.v[i] = 1.4f;
            packet.ia11.v[i] = packet.ib11.v[i] = 0.6f;
            packet.ia22.v[i] = packet.ib22.v[i] = 0.9f;
            packet.ia02.v[i] = packet.ib02.v[i] = 0.2f;
            packet.friction.v[i] = 0.3f;
            packet.compact_friction[i] = float_to_bf16(0.3f);
            for (auto &point : packet.points) {
                point.ra.x[i] = -0.3f;
                point.rb.z[i] = 0.5f;
                point.mass_scale.v[i] = 0.9f;
                point.impulse_scale.v[i] = 0.05f;
                point.normal_mass.v[i] = 0.45f;
                point.bias.v[i] = 0.2f;
                point.t1_mass.v[i] = 0.8f;
                point.t2_mass.v[i] = 0.6f;
            }
        }
        auto reference = packet;
        auto expected = bodies;
        for (int i = 0; i < 4; ++i) {
            const float dv = solve_contact_packet_3d(packet, bodies, i == 0, i == 2);
            const float scalar =
                solve_contact_packet_3d<decltype(expected), false>(reference, expected, i == 0, i == 2);
            assert(std::abs(dv - scalar) < 2e-5f);
            for (std::size_t lane = 0; lane < lanes; ++lane) {
                for (int p = 0; p < packet.point_count; ++p) {
                    const auto &a = packet.points[p], &b = reference.points[p];
                    assert(std::abs(a.normal_impulse.v[lane] - b.normal_impulse.v[lane]) < 2e-5f);
                    assert(std::abs(a.t1_impulse.v[lane] - b.t1_impulse.v[lane]) < 2e-5f);
                    assert(std::abs(a.t2_impulse.v[lane] - b.t2_impulse.v[lane]) < 2e-5f);
                }
            }
        }
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            const auto &a = bodies[i], &b = expected[i];
            assert((Vec3{a.vx - b.vx, a.vy - b.vy, a.vz - b.vz}.length() < 2e-5f));
            assert((Vec3{a.wx - b.wx, a.wy - b.wy, a.wz - b.wz}.length() < 2e-5f));
        }
    }
}

static void test_mixed_adaptive_rates() {
    auto cfg = World::Config::high_stability();
    cfg.adaptive.fast_substeps = 5;
    cfg.adaptive.slow_substeps = 2;
    cfg.adaptive.demote_quiet_frames = 1;
    cfg.adaptive.motion_gated_detection = false;
    cfg.ccd.enabled = false;
    World world(cfg);
    world.create_body().static_body().at(0, -1, 0).box(100, 1, 100).build();
    world.create_body().at(0, 0.49f, 0).box(.5f, .5f, .5f).velocity(5, 0, 0).build();
    world.create_body().at(8, 0.49f, 0).box(.5f, .5f, .5f).build();
    world.step();
    const auto &stats = world.step_statistics();
    assert(stats.detection_passes == 1);
    assert(stats.fast_island_substeps == 5 && stats.slow_island_substeps == 2);
    assert(stats.refreshed_contact_steps >= 2);
}

static void test_manifold_refresh() {
    World::Config cfg;
    cfg.gravity = {};
    cfg.ccd.enabled = false;
    cfg.position_iterations = -1;
    World w(cfg);
    Body &a = w.create_body().static_body().sphere(0.5f).build();
    Body &b = w.create_body().at(0.999f, 0, 0).sphere(0.5f).build();
    w.step();
    a.set_position({0, 3, 0});
    b.set_position({0.999f, 3, 0});
    w.step();
    assert(w.step_statistics().translated_manifolds == 1);
    b.set_shape(Sphere{0.2f});
    w.step();
    assert(w.step_statistics().constraints == 0);
}

static void test_unchanged_geometry_with_edited_properties() {
    World::Config cfg;
    cfg.ccd.enabled = false;
    cfg.gravity = {};
    World w(cfg);
    w.create_body().static_body().sphere(1).build();
    Body &b = w.create_body().at(1.999f,0,0).sphere(1).build();
    w.step();
    w.step();
    assert(w.step_statistics().unchanged_contact_steps == 1);
    assert(w.step_statistics().narrow_tests == 0);
    assert(w.step_statistics().inertia_updates == 0);
    b.inverse_inertia.m[0][0] *= 2; // Direct writes must invalidate the cached world tensor.
    w.step();
    assert(w.step_statistics().inertia_updates == 1);
    b.collision_mask = 0;
    w.step();
    assert(w.step_statistics().constraints == 0);
}

static void test_repeated_sphere_contacts_reuse_storage() {
    auto cfg = World::Config::game_default();
    cfg.gravity = {};
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(64, 0.5f, 8).build();
    std::array<Body *, 32> balls{};
    for (std::size_t i = 0; i < balls.size(); ++i)
        balls[i] = &world.create_body().at(float(i) * 2, 2, 0).sphere(0.5f).build();
    auto cycle = [&] {
        for (auto *b : balls) b->set_position({b->transform.position.x, 0.499f, 0});
        world.step();
        assert(world.step_statistics().solver_islands == balls.size());
        for (auto *b : balls) b->set_position({b->transform.position.x, 2, 0});
        // More than the contact cache's grace period. Every contact disappears
        // and every island splits before reappearing in the next cycle.
        for (int i = 0; i < 5; ++i) world.step();
        assert(world.step_statistics().constraints == 0);
    };
    for (int i = 0; i < 3; ++i) cycle();
    const auto before = allocation_count;
    for (int i = 0; i < 10; ++i) cycle();
    assert(allocation_count == before);
}

static void test_joint_island_alongside_changing_contacts() {
    for (bool interleaved : {false, true}) {
        World::Config cfg;
        cfg.interleave_joints = interleaved;
        cfg.ccd.enabled = false;
        cfg.gravity = {};
        World mixed(cfg), isolated(cfg);
        auto pendulum = [](World &world) -> Body & {
            auto &pivot = world.create_body().static_body().at(10, 0, 0).sphere(.1f).build();
            auto &arm = world.create_body().at(11, 0, 0).sphere(.1f).velocity(0, 2, 0).build();
            world.add_hinge_joint_at(pivot, arm, {10, 0, 0}, {0, 0, 1});
            return arm;
        };
        auto &arm = pendulum(mixed);
        auto &reference = pendulum(isolated);
        mixed.create_body().static_body().sphere(.5f).build();
        auto &ball = mixed.create_body().sphere(.5f).build();
        for (int i = 0; i < 40; ++i) {
            const bool touching = (i % 4 == 0);
            ball.set_position({touching ? .999f : 4.f, 0, 0}).set_velocity({});
            mixed.step();
            isolated.step();
            assert(mixed.step_statistics().constraints == (touching ? 1u : 0u));
            assert(mixed.step_statistics().solver_islands == (touching ? 2u : 1u));
            assert((arm.transform.position - reference.transform.position).length() < 1e-6f);
            assert((arm.velocity - reference.velocity).length() < 1e-6f);
        }
        assert(arm.transform.position.y > .01f);
    }
}

static void test_sphere_candidate_margin() {
    for (bool reuse : {false, true}) {
        World::Config cfg;
        cfg.gravity = {};
        cfg.ccd.enabled = false;
        cfg.ccd.tolerance = .01f;
        cfg.incremental_contacts = reuse;
        World w(cfg);
        w.create_body().static_body().sphere(.5f).build();
        auto &ball = w.create_body().at(.9f, .9f, 0).sphere(.5f).build();
        w.step();
        assert(w.step_statistics().fixture_pairs > 0 && w.step_statistics().narrow_tests == 0);
        assert(w.step_statistics().constraints == 0);
        ball.set_position({1.005f, 0, 0});
        w.step();
        assert(w.step_statistics().constraints == 1);
        ball.set_position({.9f, .9f, 0});
        w.step();
        assert(w.step_statistics().constraints == 0);
    }
}

static void test_steady_allocations() {
    auto cfg = World::Config::game_default();
    cfg.gravity = {};
    cfg.ccd.enabled = false;
    World world(cfg);
    for (int i = 0; i < 64; ++i)
        world.create_body().at(0, float(i) * 3, 0).sphere(0.3f).velocity(0.1f, 0, 0).damping(0, 0).build();
    for (int i = 0; i < 16; ++i)
        world.step();
    const auto start = allocation_count;
    for (int i = 0; i < 32; ++i)
        world.step();
    assert(allocation_count == start);
}
int main() {
    test_awake_stack_allocations();
    test_mesh_sweep_allocations();
    test_packet_parity();
    test_mixed_adaptive_rates();
    test_manifold_refresh();
    test_unchanged_geometry_with_edited_properties();
    test_joint_island_alongside_changing_contacts();
    test_sphere_candidate_margin();
    test_steady_allocations();
    test_repeated_sphere_contacts_reuse_storage();
}
