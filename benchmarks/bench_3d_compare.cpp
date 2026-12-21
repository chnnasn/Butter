#include <butter/physics3d/butter3d.h>
#include <Jolt/Jolt.h>
#include <Jolt/RegisterTypes.h>
#include <Jolt/Core/Factory.h>
#include <Jolt/Core/JobSystemSingleThreaded.h>
#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>
#include <Jolt/Physics/Constraints/PointConstraint.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

namespace allocation {
thread_local bool sampling = false;
thread_local std::size_t calls = 0;

void record() {
    if (sampling) ++calls;
}

void *aligned(std::size_t size, std::size_t alignment) {
#ifdef _MSC_VER
    return _aligned_malloc(size ? size : 1, alignment);
#else
    void *ptr = nullptr;
    return posix_memalign(&ptr, alignment, size ? size : 1) == 0 ? ptr : nullptr;
#endif
}

void free_aligned(void *ptr) {
#ifdef _MSC_VER
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}
} // namespace allocation

void *operator new(std::size_t size) {
    allocation::record();
    if (void *ptr = std::malloc(size ? size : 1)) return ptr;
    throw std::bad_alloc();
}
void *operator new(std::size_t size, std::align_val_t alignment) {
    allocation::record();
    if (void *ptr = allocation::aligned(size, std::size_t(alignment))) return ptr;
    throw std::bad_alloc();
}
void *operator new[](std::size_t size) { return ::operator new(size); }
void *operator new[](std::size_t size, std::align_val_t alignment) { return ::operator new(size, alignment); }
void operator delete(void *ptr) noexcept { std::free(ptr); }
void operator delete[](void *ptr) noexcept { std::free(ptr); }
void operator delete(void *ptr, std::size_t) noexcept { std::free(ptr); }
void operator delete[](void *ptr, std::size_t) noexcept { std::free(ptr); }
void operator delete(void *ptr, std::align_val_t) noexcept { allocation::free_aligned(ptr); }
void operator delete[](void *ptr, std::align_val_t) noexcept { allocation::free_aligned(ptr); }
void operator delete(void *ptr, std::size_t, std::align_val_t) noexcept { allocation::free_aligned(ptr); }
void operator delete[](void *ptr, std::size_t, std::align_val_t) noexcept { allocation::free_aligned(ptr); }

namespace bp = butter::physics3d;
using bp::Vec3;
constexpr float dt = 1.0f / 60;
constexpr int warmup = 15;
constexpr int frames = 180;
enum class Scenario { stack, mass_ratio, chain, fast, obstacles, queries, free, spheres };

struct BodySpec {
    Vec3 position{};
    Vec3 extents{.5f, .5f, .5f};
    float mass = 1;
    Vec3 velocity{};
    bool sphere = false;
    bool bullet = false;
};

struct Scene {
    Scenario kind;
    std::vector<BodySpec> bodies;
    Vec3 gravity{0, -9.81f, 0};
    std::size_t stack_height = 0;
};

Scene make_scene(Scenario kind) {
    Scene s{kind};
    if (kind == Scenario::fast || kind == Scenario::queries || kind == Scenario::free) s.gravity = {};
    if (kind == Scenario::stack || kind == Scenario::mass_ratio || kind == Scenario::obstacles) {
        s.bodies.push_back({{0, -.5f, 0}, {20, .5f, 20}, 0});
        s.stack_height = kind == Scenario::mass_ratio ? 6 : 20;
        for (std::size_t i = 0; i < s.stack_height; ++i) {
            BodySpec b{{0, .5f + float(i), 0}};
            if (kind == Scenario::mass_ratio && i + 1 == s.stack_height) b.mass = 50;
            s.bodies.push_back(b);
        }
        if (kind == Scenario::obstacles)
            for (int i = 0; i < 256; ++i)
                s.bodies.push_back({{4.f + 2 * (i % 16), 1, 4.f + 2 * (i / 16)}, {.5f, 1, .5f}, 0});
    } else if (kind == Scenario::chain) {
        for (int i = 0; i <= 24; ++i)
            s.bodies.push_back({{0, float(25 - i), 0}, {.1f, .45f, .1f}, i == 0 ? 0.f : 1.f,
                                {i == 24 ? 2.f : 0.f, 0, 0}});
    } else if (kind == Scenario::fast) {
        s.bodies.push_back({{2, 0, 0}, {.05f, 2, 100}, 0});
        for (int i = 0; i < 32; ++i)
            s.bodies.push_back({{0, 0, float(i)}, {.2f, .2f, .2f}, 1, {240, 0, 0}, true, true});
    } else if (kind == Scenario::queries || kind == Scenario::free) {
        for (int i = 0; i < 256; ++i) {
            BodySpec b{{float(i % 16) * 3, 0, float(i / 16) * 3}};
            if (kind == Scenario::queries) b.mass = 0;
            else b.velocity = {.5f, .25f, -.125f};
            s.bodies.push_back(b);
        }
    } else {
        s.bodies.push_back({{0, -.5f, 0}, {40, .5f, 40}, 0});
        for (int i = 0; i < 128; ++i)
            s.bodies.push_back({{float(i % 16) - 8, 1.f + float(i / 64), float(i / 16 % 4)},
                                {.38f, .38f, .38f}, 1, {.3f, 0, .1f}, true});
    }
    return s;
}

class ButterSimulation {
    bp::World world;
    std::vector<bp::Body *> bodies;
    static bp::World::Config config(const Scene &s) {
        auto cfg = bp::World::Config::game_default();
        cfg.gravity = s.gravity;
        cfg.solver_iterations = 8;
        cfg.position_iterations = 3;
        return cfg;
    }
public:
    explicit ButterSimulation(const Scene &s) : world(config(s)) {
        for (const auto &spec : s.bodies) {
            auto b = world.create_body();
            b.at(spec.position).velocity(spec.velocity.x, spec.velocity.y, spec.velocity.z)
                .friction(.5f).restitution(0).damping(0, 0).bullet(spec.bullet);
            if (spec.mass == 0) b.static_body();
            else b.dynamic().mass(spec.mass);
            if (spec.sphere) b.sphere(spec.extents.x);
            else b.box(spec.extents.x, spec.extents.y, spec.extents.z);
            bodies.push_back(&b.build());
        }
        if (s.kind == Scenario::chain)
            for (std::size_t i = 1; i < bodies.size(); ++i)
                world.add_ball_socket_joint_at(*bodies[i - 1], *bodies[i], s.bodies[i].position + Vec3{0, .5f, 0});
    }

    void reset(std::size_t i, const BodySpec &b) {
        bodies[i]->set_position(b.position).set_velocity(b.velocity).set_angular_velocity({});
    }
    Vec3 point(std::size_t i, Vec3 local = {}) const { return bp::transform_point(bodies[i]->transform, local); }
    void step() { world.step(dt); }

    float query(const Scene &s) {
        float worst = 0;
        world.query_batch([&](const bp::World::QueryBatch &batch) {
            for (std::size_t i = 0; i < s.bodies.size(); ++i) {
                auto h = batch.raycast(s.bodies[i].position + Vec3{0, 2, 0}, {0, -1, 0}, 5);
                if (!h || h->body_index != bodies[i]->slot) worst = std::numeric_limits<float>::infinity();
                else worst = std::max(worst, std::abs(h->distance - 1.5f));
            }
        });
        return worst;
    }
};

class Layers final : public JPH::BroadPhaseLayerInterface, public JPH::ObjectLayerPairFilter,
                     public JPH::ObjectVsBroadPhaseLayerFilter {
public:
    JPH::uint GetNumBroadPhaseLayers() const override { return 2; }
    JPH::BroadPhaseLayer GetBroadPhaseLayer(JPH::ObjectLayer layer) const override {
        return JPH::BroadPhaseLayer(static_cast<JPH::uint8>(layer));
    }
    bool ShouldCollide(JPH::ObjectLayer a, JPH::ObjectLayer b) const override { return a != 0 || b != 0; }
    bool ShouldCollide(JPH::ObjectLayer a, JPH::BroadPhaseLayer b) const override {
        return a != 0 || b.GetValue() != 0;
    }
#if defined(JPH_EXTERNAL_PROFILE) || defined(JPH_PROFILE_ENABLED)
    const char *GetBroadPhaseLayerName(JPH::BroadPhaseLayer b) const override {
        return b.GetValue() ? "dynamic" : "static";
    }
#endif
};

JPH::Vec3 to_jolt(Vec3 v) { return {v.x, v.y, v.z}; }
Vec3 from_jolt(JPH::Vec3 v) { return {v.GetX(), v.GetY(), v.GetZ()}; }

class JoltSimulation {
    Layers layers;
    JPH::TempAllocatorImpl temp{16 * 1024 * 1024};
    JPH::JobSystemSingleThreaded jobs{JPH::cMaxPhysicsJobs};
    JPH::PhysicsSystem world;
    std::vector<JPH::BodyID> bodies;
public:
    explicit JoltSimulation(const Scene &s) {
        world.Init(2048, 0, 8192, 8192, layers, layers, layers);
        world.SetGravity(to_jolt(s.gravity));
        auto settings = world.GetPhysicsSettings();
        settings.mNumVelocitySteps = 8;
        settings.mNumPositionSteps = 3;
        world.SetPhysicsSettings(settings);

        auto &interface = world.GetBodyInterface();
        for (const auto &spec : s.bodies) {
            JPH::RefConst<JPH::Shape> shape;
            if (spec.sphere) shape = new JPH::SphereShape(spec.extents.x);
            else shape = new JPH::BoxShape(to_jolt(spec.extents));
            bool dynamic = spec.mass > 0;
            JPH::BodyCreationSettings b(shape, to_jolt(spec.position), JPH::Quat::sIdentity(),
                dynamic ? JPH::EMotionType::Dynamic : JPH::EMotionType::Static, dynamic ? 1 : 0);
            b.mFriction = .5f;
            b.mRestitution = b.mLinearDamping = b.mAngularDamping = 0;
            b.mMaxLinearVelocity = 500;
            b.mLinearVelocity = to_jolt(spec.velocity);
            if (dynamic) {
                b.mOverrideMassProperties = JPH::EOverrideMassProperties::CalculateInertia;
                b.mMassPropertiesOverride.mMass = spec.mass;
            }
            if (spec.bullet) b.mMotionQuality = JPH::EMotionQuality::LinearCast;
            auto id = interface.CreateAndAddBody(b, dynamic ? JPH::EActivation::Activate : JPH::EActivation::DontActivate);
            if (id.IsInvalid()) throw std::runtime_error("Jolt body creation failed");
            bodies.push_back(id);
        }
        if (s.kind == Scenario::chain) {
            for (std::size_t i = 1; i < bodies.size(); ++i) {
                JPH::PointConstraintSettings joint;
                joint.mPoint1 = joint.mPoint2 = to_jolt(s.bodies[i].position + Vec3{0, .5f, 0});
                world.AddConstraint(interface.CreateConstraint(&joint, bodies[i - 1], bodies[i]));
            }
        }
        world.OptimizeBroadPhase();
    }

    void reset(std::size_t i, const BodySpec &b) {
        world.GetBodyInterface().SetPositionRotationAndVelocity(bodies[i], to_jolt(b.position), JPH::Quat::sIdentity(),
                                                               to_jolt(b.velocity), JPH::Vec3::sZero());
    }
    Vec3 point(std::size_t i, Vec3 local = {}) const {
        return from_jolt(world.GetBodyInterface().GetWorldTransform(bodies[i]) * to_jolt(local));
    }
    void step() {
        if (world.Update(dt, 1, &temp, &jobs) != JPH::EPhysicsUpdateError::None)
            throw std::runtime_error("Jolt physics update exhausted its fixed pool");
    }
    float query(const Scene &s) {
        float worst = 0;
        for (std::size_t i = 0; i < s.bodies.size(); ++i) {
            JPH::RRayCast ray{to_jolt(s.bodies[i].position + Vec3{0, 2, 0}), {0, -5, 0}};
            JPH::RayCastResult h;
            if (!world.GetNarrowPhaseQuery().CastRay(ray, h) || h.mBodyID != bodies[i])
                worst = std::numeric_limits<float>::infinity();
            else worst = std::max(worst, std::abs(h.mFraction * 5 - 1.5f));
        }
        return worst;
    }
};

template<class Simulation>
float geometry_error(const Scene &s, const Simulation &sim, int frame) {
    float worst = 0;
    auto observe = [&](float error) {
        if (!std::isfinite(error)) worst = std::numeric_limits<float>::infinity();
        else worst = std::max(worst, error);
    };
    for (std::size_t i = 0; i < s.bodies.size(); ++i) {
        const auto &b = s.bodies[i];
        if (b.mass == 0) continue;
        Vec3 p = sim.point(i);
        if (s.stack_height > 0) observe((p - b.position).length());
        else if (s.kind == Scenario::chain)
            observe((sim.point(i - 1, {0, -.5f, 0}) - sim.point(i, {0, .5f, 0})).length());
        else if (s.kind == Scenario::fast) observe(std::abs(p.x - 1.75f));
        else if (s.kind == Scenario::free) observe((p - b.position - b.velocity * (float(frame + 1) * dt)).length());
        else if (s.kind == Scenario::spheres) {
            observe(b.extents.y - p.y);
            // After one second a ball should have landed on the floor or on its partner.
            if (frame >= 60) observe(p.y - (i <= 64 ? b.extents.y : 3 * b.extents.y));
        }
    }
    return worst;
}

struct Stats {
    std::vector<double> times;
    std::size_t allocations = 0;
    float error = 0;
};

template<class Simulation>
void measure(const Scene &s, Stats &stats) {
    Simulation sim(s);
    for (int frame = 0; frame < warmup + frames; ++frame) {
        if (s.kind == Scenario::fast)
            for (std::size_t i = 1; i < s.bodies.size(); ++i) sim.reset(i, s.bodies[i]);
        allocation::calls = 0;
        allocation::sampling = frame >= warmup;
        auto begin = std::chrono::steady_clock::now();
        float error = 0;
        if (s.kind == Scenario::queries) error = sim.query(s);
        else sim.step();
        auto end = std::chrono::steady_clock::now();
        allocation::sampling = false;
        if (frame >= warmup) {
            stats.times.push_back(std::chrono::duration<double, std::micro>(end - begin).count());
            stats.allocations += allocation::calls;
        }
        if (s.kind != Scenario::queries) error = geometry_error(s, sim, frame);
        stats.error = std::max(stats.error, error);
    }
}

bool report(const char *scene, const char *engine, Stats &stats, float gate) {
    std::sort(stats.times.begin(), stats.times.end());
    auto percentile = [&](int p) { return stats.times[(p * stats.times.size() + 99) / 100 - 1]; };
    bool pass = std::isfinite(stats.error) && stats.error <= gate;
    std::printf("%s,%s,%zu,%.3f,%.3f,%.3f,%zu,%.6g,%.6g,%s\n",
                scene, engine, stats.times.size(), percentile(50), percentile(95), percentile(99),
                stats.allocations, stats.error, gate, pass ? "PASS" : "FAIL");
    return pass;
}

int main() {
    JPH::RegisterDefaultAllocator();
    // Jolt's allocator uses malloc directly. Count it alongside the C++ heap.
    static auto jolt_allocate = JPH::Allocate;
    static auto jolt_aligned = JPH::AlignedAllocate;
    JPH::Allocate = [](std::size_t n) { allocation::record(); return jolt_allocate(n); };
    JPH::AlignedAllocate = [](std::size_t n, std::size_t a) { allocation::record(); return jolt_aligned(n, a); };
    JPH::Factory::sInstance = new JPH::Factory;
    JPH::RegisterTypes();
    struct Entry { Scenario kind; const char *name; float gate; };
    constexpr Entry cases[] = {
        {Scenario::stack, "stack", .20f}, {Scenario::mass_ratio, "mass_ratio", .20f},
        {Scenario::chain, "chain", .05f}, {Scenario::fast, "fast", .05f},
        {Scenario::obstacles, "obstacles", .20f}, {Scenario::queries, "queries", .001f},
        {Scenario::free, "free", .001f}, {Scenario::spheres, "spheres", .05f}
    };
    bool pass = true;
    std::fprintf(stderr, "Jolt 5.7.0 %s, Butter %s, %s %s, dt=1/60, %d warmup + %d samples per trial\n",
                 BUTTER_JOLT_REVISION, BUTTER_SOURCE_HASH, BUTTER_COMPILER, BUTTER_BUILD_CONFIG, warmup, frames);
    std::puts("scene,engine,samples,p50_us,p95_us,p99_us,allocations,max_error_m,gate_m,result");
    for (auto c : cases) {
        Scene s = make_scene(c.kind);
        Stats butter, jolt;
        measure<ButterSimulation>(s, butter);
        measure<JoltSimulation>(s, jolt);
        measure<JoltSimulation>(s, jolt);
        measure<ButterSimulation>(s, butter);
        pass &= report(c.name, "Butter", butter, c.gate);
        pass &= report(c.name, "Jolt-5.7.0", jolt, c.gate);
    }
    JPH::UnregisterTypes();
    delete JPH::Factory::sInstance;
    JPH::Factory::sInstance = nullptr;
    return pass ? 0 : 1;
}
