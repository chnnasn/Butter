// Same scene definitions, two native engines. Timing never includes quality
// measurement, construction or forced wake-up. CSV is suitable for budget
// sweeps; it deliberately does not label unequal errors as a speedup.
#include <butter/physics2d/butter2d.h>
#include <box2d/box2d.h>
#include "task_pool.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

static thread_local bool count_new = false;
static thread_local std::size_t new_calls = 0, new_bytes = 0;
void *operator new(std::size_t n) {
    void *p = std::malloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    if (count_new) { ++new_calls; new_bytes += n; }
    return p;
}
void operator delete(void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void *operator new[](std::size_t n) { return ::operator new(n); }
void operator delete[](void *p) noexcept { ::operator delete(p); }
void operator delete[](void *p, std::size_t) noexcept { ::operator delete(p); }

namespace bp = butter::physics2d;
constexpr float dt = 1.0f / 60;
struct BodyDef {
    float x{}, y{}, hx{.5f}, hy{.5f}, mass{1}, vx{}, vy{};
    bool fixed{}, bullet{}, circle{};
    bool kinematic{};
};
struct JointDef { int a{}, b{}; float x{}, y{}; };
struct Scene {
    std::string name;
    std::vector<BodyDef> bodies;
    std::vector<JointDef> joints;
    float gravity{-9.81f};
    bool floor{true};
    int top{-1};
    float ideal_top{};
    int probe{-1};
};
Scene scene(const std::string &name, int count) {
    Scene s; s.name = name;
    if (name == "queries" || name == "queries_grid" || name == "free" || name == "fast") {
        s.gravity = 0; s.floor = false;
    }
    if (s.floor) s.bodies.push_back({0, -.5f, float(std::max(1000, count)), .5f, 0, 0, 0, true});
    if (name == "stack" || name == "sleep_stack" || name == "mass_ratio" || name == "obstacles") {
        const int n = name == "mass_ratio" ? 11 : 20;
        for (int i = 0; i < n; ++i)
            s.bodies.push_back({0, .5f + float(i) * 1.01f, .5f, .5f,
                               name == "mass_ratio" && i == n-1 ? 50.0f : 1.0f});
        s.top = int(s.bodies.size()) - 1; s.ideal_top = float(n) - .5f;
        if (name == "obstacles")
            for (int i = 0; i < count; ++i)
                s.bodies.push_back({50 + float(i % 100) * 3, 10 + float(i / 100) * 3,
                                   .5f, .5f, 0, 0, 0, true});
    } else if (name == "circle_pile") {
        s.bodies.push_back({-10.5f, 15.0f, .5f, 16.0f, 0, 0, 0, true});
        s.bodies.push_back({10.5f, 15.0f, .5f, 16.0f, 0, 0, 0, true});
        const int n = std::min(count, 400);
        const int cols = 20;
        for (int i = 0; i < n; ++i) {
            const int col = i % cols, row = i / cols;
            BodyDef d;
            d.x = -8.5f + float(col) * 0.88f + ((row & 1) ? 0.22f : -0.11f);
            d.y = 0.55f + float(row) * 0.84f;
            d.hx = d.hy = 0.4f;
            d.circle = true;
            s.bodies.push_back(d);
        }
    } else if (name == "box_pile") {
        s.bodies.push_back({-10.5f, 15.0f, .5f, 16.0f, 0, 0, 0, true});
        s.bodies.push_back({10.5f, 15.0f, .5f, 16.0f, 0, 0, 0, true});
        const int n = std::min(count, 200);
        const int cols = 10;
        for (int i = 0; i < n; ++i) {
            const int col = i % cols, row = i / cols;
            BodyDef d;
            d.x = -7.65f + float(col) * 1.65f + ((row & 1) ? 0.18f : -0.18f);
            d.y = 0.5f + float(row) * 0.96f;
            d.hx = d.hy = 0.45f;
            s.bodies.push_back(d);
        }
    } else if (name == "queries_grid") {
        const int side = std::max(1, int(std::ceil(std::sqrt(double(count)))));
        for (int r = 0; r < side; ++r)
            for (int c = 0; c < side; ++c)
                s.bodies.push_back({float(c) * 3.0f, float(r) * 3.0f, .5f, .5f, 0, 0, 0, true});
    } else if (name == "chain") {
        s.floor = false;
        s.bodies.clear();
        s.bodies.push_back({0, 10, .1f, .1f, 0, 0, 0, true});
        for (int i = 1; i <= 24; ++i) {
            s.bodies.push_back({0, 10 - i * .5f, .04f, .25f});
            s.joints.push_back({i-1, i, 0, 10 - i * .5f + .25f});
        }
    } else if (name == "fast") {
        s.bodies.push_back({0, 0, .05f, float(count) * 2, 0, 0, 0, true});
        // Spawn far enough that at 100 m/s the first wall impact lands around
        // frame 90: past the 60-frame warmup, so the measured window contains
        // the impact and its settling instead of an empty flight. The old -5 m
        // spawn impacted at frame 3, inside the warmup, and the measurement
        // never saw the collision it was named for.
        for (int i = 0; i < count; ++i)
            s.bodies.push_back({-150.5f, float(i) * 2, .1f, .1f, 1, 100, 0, false, true});
    } else if (name == "circles") {
        for (int i = 0; i < count; ++i) {
            BodyDef d; d.x = (float(i) - count * .5f) * 1.5f; d.y = .5f; d.circle = true;
            s.bodies.push_back(d);
        }
    } else if (name == "queries" || name == "free") {
        for (int i = 0; i < count; ++i)
            s.bodies.push_back({5 + float(i) * 3, 0, .5f, .5f, 1,
                               name == "free" ? 1.0f : 0.0f, 0, name == "queries"});
    } else throw std::invalid_argument("unknown scenario");
    if (name != "queries" && name != "queries_grid" && name != "sleep_stack") {
        s.probe = int(s.bodies.size());
        BodyDef probe; probe.y = 10000; probe.vx = 1; probe.kinematic = true;
        s.bodies.push_back(probe);
    }
    return s;
}
struct State { float x, y, angle, vx, vy, spin; bool awake; };
struct Butter {
    std::unique_ptr<TaskPool> tasks;
    bp::World world;
    std::vector<bp::Body *> bodies;
    std::vector<bp::HingeJoint *> joints;
    std::string mode;
    static bp::World::Config config(const Scene &s, int iterations, int substeps, const std::string &mode, TaskPool *pool, bool profile) {
        bp::World::Config c;
        c.gravity = {0, s.gravity}; c.solver_iterations = iterations; c.substeps = substeps;
        if (mode == "baseline") {
            c.cache_solver_islands = c.buffered_velocities = false;
            c.ccd.tight_fixture_bounds = false;
            c.detailed_profiling = true;
        } else if (mode == "soft") c.contact_hertz = 20;
        else if (mode == "simd") c.simd_contacts = true;
        else if (mode == "colored" || mode == "double_detect") {
            c.graph_colored_simd = true;
            c.single_detect = mode != "double_detect";
        }
        else if (mode == "adaptive") c.velocity_tolerance = 0.001f;
        else if (mode == "priority") c.prioritize_contacts = true;
        else if (mode == "compact" || mode == "scheduled") {
            c.graph_colored_simd = true;
            c.compact_packet_friction = true;
            if (mode == "scheduled") {
                c.prioritize_contacts = true;
                c.velocity_tolerance = 0.001f;
            }
        }
        else if (mode == "strict") c.track_direct_field_writes = false;
        else if (mode == "bullets_only") { c.ccd.bullets_only = true; c.position_iterations = 3; c.track_direct_field_writes = false; }
        else if (mode == "pos3") c.position_iterations = 3;
        else if (mode == "lightweight") { c.lightweight_substeps = true; c.track_direct_field_writes = false; }
        else if (mode == "tgs") { c.lightweight_substeps = true; c.track_direct_field_writes = false; c.contact_hertz = 30; }
        else if (mode == "tgs60") { c.lightweight_substeps = true; c.track_direct_field_writes = false; c.contact_hertz = 60; c.relaxation_iterations = 1; }
        else if (mode == "anchors") c.translated_box_contacts = true;
        c.detailed_profiling |= profile;
        if (pool) c.parallel_for = [pool](std::size_t n, const std::function<void(std::size_t)> &job) { pool->run(n,job); };
        return c;
    }
    Butter(const Scene &s, int it, int sub, const std::string &m, bool profile = false)
        : tasks(m == "parallel" ? std::make_unique<TaskPool>(3) : nullptr),
          world(config(s, it, sub, m, tasks.get(), profile)), mode(m) {
        for (const auto &d : s.bodies) {
            auto b = world.create_body().at(d.x, d.y).box(d.hx, d.hy).mass(d.mass)
                        .velocity(d.vx, d.vy).friction(.6f).restitution(0).bullet(d.bullet);
            if (d.fixed) b.static_body();
            if (d.kinematic) b.kinematic();
            if (d.circle) b.circle(d.hx);
            auto &body = b.build();
            body.linear_damping = body.angular_damping = 0;
            bodies.push_back(&body);
        }
        for (const auto &j : s.joints) {
            auto &joint = world.add_hinge_joint_at(*bodies[j.a], *bodies[j.b], {j.x, j.y});
            joint.collide_connected = false; joints.push_back(&joint);
        }
    }
    void wake() { for (auto *b : bodies) if (b->type == bp::BodyType::Dynamic) b->wake(); }
    void step() { world.step(dt); }
    State state(std::size_t i) const {
        const auto &b = *bodies[i];
        return {b.transform.position.x,b.transform.position.y,b.transform.angle,
                b.velocity.x,b.velocity.y,b.angular_velocity,!b.sleeping};
    }
    double gap() const {
        double result = 0;
        for (auto *j : joints) {
            auto a = j->a->transform.position + bp::rotate(j->anchor_a, bp::Rot(j->a->transform.angle));
            auto b = j->b->transform.position + bp::rotate(j->anchor_b, bp::Rot(j->b->transform.angle));
            result = std::max(result, double((a-b).length()));
        }
        return result;
    }
    double query(bool grid = false) {
        double sum = 0;
        auto run = [&](const auto &q) {
            if (!grid) {
                for (int i = 0; i < 100; ++i) {
                    auto hit = q.raycast({0,0},{1,0},100000);
                    if (hit) sum += hit->distance;
                }
                return;
            }
            for (int i = 0; i < 100; ++i) {
                const float angle = float(i) * 0.062831853f + 0.13f;
                const bp::Vec2 dir{std::cos(angle), std::sin(angle)};
                const bp::Vec2 origin{1.5f + float(i % 10) * 9.0f, 1.5f + float(i / 10) * 9.0f};
                auto hit = q.raycast(origin, dir, 200.0f);
                if (hit) sum += hit->distance;
            }
        };
        if (mode == "baseline") run(world); else world.query_batch(run);
        return sum;
    }
    std::size_t limits() const {
        const auto &c = world.ccd_statistics();
        return c.budget_exhaustions + c.non_convergences + c.zero_time_repeats;
    }
};
struct Box2D {
    struct WorldOwner {
        b2WorldId id{};
        ~WorldOwner() { if (B2_IS_NON_NULL(id)) b2DestroyWorld(id); }
        operator b2WorldId() const { return id; }
    } world;
    std::vector<b2BodyId> bodies;
    std::vector<b2JointId> joints;
    int substeps;

    Box2D(const Scene &s, int, int sub, const std::string &, bool = false) : substeps(sub) {
        auto def = b2DefaultWorldDef();
        def.gravity = {0, s.gravity};
        def.workerCount = 1;
        bodies.reserve(s.bodies.size());
        joints.reserve(s.joints.size());
        world.id = b2CreateWorld(&def);
        if (B2_IS_NULL(world.id)) throw std::runtime_error("Box2D world creation failed");
        for (const auto &d : s.bodies) {
            auto bd = b2DefaultBodyDef();
            bd.type = d.fixed ? b2_staticBody : d.kinematic ? b2_kinematicBody : b2_dynamicBody;
            bd.position = {d.x, d.y};
            bd.linearVelocity = {d.vx, d.vy};
            bd.isBullet = d.bullet;
            const auto body = b2CreateBody(world, &bd);
            if (B2_IS_NULL(body)) throw std::runtime_error("Box2D body creation failed");
            auto shape = b2DefaultShapeDef();
            shape.material.friction = .6f;
            shape.material.restitution = 0;
            b2ShapeId id;
            if (d.circle) {
                shape.density = d.mass / (B2_PI * d.hx * d.hx);
                const b2Circle circle{{0, 0}, d.hx};
                id = b2CreateCircleShape(body, &shape, &circle);
            } else {
                shape.density = d.mass / (4 * d.hx * d.hy);
                const auto box = b2MakeBox(d.hx, d.hy);
                id = b2CreatePolygonShape(body, &shape, &box);
            }
            if (B2_IS_NULL(id)) throw std::runtime_error("Box2D shape creation failed");
            bodies.push_back(body);
        }
        for (const auto &j : s.joints) {
            auto jd = b2DefaultRevoluteJointDef();
            jd.base.bodyIdA = bodies[j.a];
            jd.base.bodyIdB = bodies[j.b];
            jd.base.localFrameA.p = b2Body_GetLocalPoint(bodies[j.a], {j.x, j.y});
            jd.base.localFrameB.p = b2Body_GetLocalPoint(bodies[j.b], {j.x, j.y});
            jd.base.collideConnected = false;
            auto id = b2CreateRevoluteJoint(world, &jd);
            if (B2_IS_NULL(id)) throw std::runtime_error("Box2D joint creation failed");
            joints.push_back(id);
        }
    }
    Box2D(const Box2D &) = delete;
    Box2D &operator=(const Box2D &) = delete;
    void wake() {
        for (auto b : bodies) if (b2Body_GetType(b) == b2_dynamicBody) b2Body_SetAwake(b, true);
    }
    void step() { b2World_Step(world, dt, substeps); }
    State state(std::size_t i) const {
        const auto b = bodies[i];
        const auto p = b2Body_GetPosition(b);
        const auto v = b2Body_GetLinearVelocity(b);
        return {p.x, p.y, b2Rot_GetAngle(b2Body_GetRotation(b)), v.x, v.y,
                b2Body_GetAngularVelocity(b), b2Body_IsAwake(b)};
    }
    double gap() const {
        double result = 0;
        for (auto j : joints) {
            const auto a = b2Body_GetWorldPoint(b2Joint_GetBodyA(j), b2Joint_GetLocalFrameA(j).p);
            const auto b = b2Body_GetWorldPoint(b2Joint_GetBodyB(j), b2Joint_GetLocalFrameB(j).p);
            result = std::max(result, double(b2Length(b2SubPos(a, b))));
        }
        return result;
    }
    double query(bool grid = false) {
        double sum = 0;
        const auto filter = b2DefaultQueryFilter();
        for (int i = 0; i < 100; ++i) {
            const float distance = grid ? 200.0f : 100000.0f;
            b2Pos origin{};
            b2Vec2 delta{distance, 0};
            if (grid) {
                const float angle = float(i) * 0.062831853f + 0.13f;
                origin = {1.5f + float(i % 10) * 9.0f, 1.5f + float(i / 10) * 9.0f};
                delta = {distance * std::cos(angle), distance * std::sin(angle)};
            }
            const auto hit = b2World_CastRayClosest(world, origin, delta, filter);
            if (hit.hit) sum += distance * hit.fraction;
        }
        return sum;
    }
    std::size_t limits() const { return 0; } // Not exposed by Box2D; printed as unavailable below.
};

// Maximum overlap of the actual outlines, including the initial collapse.
struct PileOutline {
    double x, y, c, s, hx, hy;
};
double pile_depth(const PileOutline &a, const PileOutline &b, bool circle) {
    const double dx = b.x - a.x, dy = b.y - a.y;
    if (circle) return a.hx + b.hx - std::hypot(dx, dy);
    const double c = std::abs(a.c * b.c + a.s * b.s), s = std::abs(a.c * b.s - a.s * b.c);
    return std::min({a.hx + b.hx*c + b.hy*s - std::abs(dx*a.c + dy*a.s),
                     a.hy + b.hx*s + b.hy*c - std::abs(dy*a.c - dx*a.s),
                     b.hx + a.hx*c + a.hy*s - std::abs(dx*b.c + dy*b.s),
                     b.hy + a.hx*s + a.hy*c - std::abs(dy*b.c - dx*b.s)});
}

template<class Engine> void run(const Scene &s, const char *engine_name, int frames, int it, int sub,
                                 bool awake, const std::string &mode, int round, bool profile, bool quality_trace) {
    Engine engine(s,it,sub,mode,profile);
    std::array<double, 17> phase_totals{};
    std::vector<double> times; times.reserve(frames);
    std::size_t active=0, allocations=0, bytes=0, limits=0, visits_saved=0;
    double penetration=0,gap=0,query_sum=0,residual=0;
    double max_pair_depth = 0;
    const bool pile = quality_trace && (s.name == "box_pile" || s.name == "circle_pile");
    std::vector<PileOutline> outlines;
    if (pile) outlines.reserve(s.bodies.size());
    const bool is_query = s.name == "queries" || s.name == "queries_grid";
    const int warmup = s.name == "sleep_stack" ? 300 : 60;
    for(int frame=-warmup;frame<frames;++frame) {
        if(awake) engine.wake();
        if(frame>=0)
            for(std::size_t i=0;i<s.bodies.size();++i)
                active += !s.bodies[i].fixed && !s.bodies[i].kinematic && engine.state(i).awake;
        new_calls=new_bytes=0; count_new=frame>=0;
        const auto start=std::chrono::steady_clock::now();
        if(is_query) query_sum=engine.query(s.name=="queries_grid"); else engine.step();
        const double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        count_new=false;
        if(frame>=0) { times.push_back(ms); allocations+=new_calls; bytes+=new_bytes; limits+=engine.limits(); }
        if constexpr (std::is_same_v<Engine, Butter>) {
            if (frame >= 0 && !is_query) {
                const auto &stats = engine.world.step_statistics();
                visits_saved += stats.velocity_constraint_visits_saved;
                if (profile) {
                    const decltype(phase_totals) sample{stats.detection_ms, stats.position_ms,
                        stats.velocity_ms, stats.ccd_ms, stats.color_build_ms, stats.packet_prepare_ms,
                        double(stats.color_builds), double(stats.color_edges_reused),
                        double(stats.colored_contact_visits), double(stats.simd_packets), double(stats.mixed_packets),
                        double(stats.position_clamps), double(stats.projection_sweeps),
                        double(engine.world.ccd_statistics().impacts), double(stats.toi_refresh_windows),
                        double(stats.toi_refresh_windows != 0), double(stats.detection_passes)};
                    for (std::size_t i = 0; i < sample.size(); ++i) phase_totals[i] += sample[i];
                }
            }
        }
        if(s.probe >= 0) {
            const double expected = double(frame + warmup + 1) * dt;
            if(std::abs(engine.state(s.probe).x - expected) > 1e-4 + 1e-5 * expected)
                throw std::runtime_error("independent motion probe did not advance full time");
        } else if(s.name == "queries" && std::abs(query_sum - 450) > .01) throw std::runtime_error("ray query checksum failed");
        else if(s.name == "queries_grid" && !(std::isfinite(query_sum) && query_sum > 0)) throw std::runtime_error("grid ray query checksum failed");
        outlines.clear();
        for(std::size_t i=0;i<s.bodies.size();++i) if(!s.bodies[i].fixed && !s.bodies[i].kinematic) {
            auto b=engine.state(i);
            if(!std::isfinite(b.x+b.y+b.angle+b.vx+b.vy+b.spin))
                throw std::runtime_error("non-finite simulation state");
            const auto &d=s.bodies[i];
            const double ex=d.circle ? d.hx : std::abs(std::cos(b.angle))*d.hx+std::abs(std::sin(b.angle))*d.hy;
            const double ey=d.circle ? d.hx : std::abs(std::sin(b.angle))*d.hx+std::abs(std::cos(b.angle))*d.hy;
            if (pile) {
                const PileOutline outline{b.x, b.y, std::cos(double(b.angle)), std::sin(double(b.angle)), d.hx, d.hy};
                for (const auto &other : outlines)
                    max_pair_depth = std::max(max_pair_depth, pile_depth(outline, other, d.circle));
                outlines.push_back(outline);
            }
            if(s.floor) penetration=std::max(penetration,ey-b.y);
            if(s.name=="fast") penetration=std::max(penetration,double(b.x)+ex+.05);
            residual=std::max(residual,std::hypot(double(b.vx),double(b.vy)));
        }
        gap=std::max(gap,engine.gap());
    }
    if constexpr (std::is_same_v<Engine, Butter>) {
        if (profile && !is_query) {
            std::fprintf(stderr, "profile,%s,%s,%d", s.name.c_str(), mode.c_str(), round);
            for (auto total : phase_totals) std::fprintf(stderr, ",%.6f", total / frames);
            std::fputc('\n', stderr);
        }
    }
    if (pile)
        std::fprintf(stderr, "quality,%s,%s,%d,%d,%d,%.9f,%.9f\n", engine_name,
                     s.name.c_str(), round, it, sub, penetration, max_pair_depth);
    double mean=0; for(double t:times) mean+=t; mean/=times.size();
    std::sort(times.begin(),times.end());
    auto quantile=[&](double q){return times[std::size_t(std::ceil(q*times.size()))-1];};
    const double top_error=s.top<0 ? 0 : std::abs(engine.state(s.top).y-s.ideal_top);
    std::printf("%s,%s,%s,%d,%d,%d,%d,%d,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%zu,%zu,%zu,",
        engine_name,mode.c_str(),s.name.c_str(),round,int(s.bodies.size()),frames,it,sub,awake?"awake":"natural",
        mean,quantile(.5),quantile(.95),quantile(.99),times.back(),penetration,gap,top_error,active,allocations,bytes);
    if constexpr(std::is_same_v<Engine,Butter>) std::printf("%zu",limits); else std::printf("unavailable");
    const bool quality = penetration <= (s.name == "fast" ? .001 : .025) && gap <= .05 && top_error <= .5;
    std::printf(",%.9f,%.9f,%.9f,%d,",query_sum,residual,is_query?0:double(frames)*dt,int(quality));
    if constexpr (std::is_same_v<Engine, Butter>) std::printf("%zu\n", visits_saved);
    else std::puts("unavailable");
    std::fflush(stdout);
}
int main(int argc,char **argv) try {
    const std::string selected=argc>1?argv[1]:"all";
    const int frames=argc>2?std::stoi(argv[2]):300,count=argc>3?std::stoi(argv[3]):1000;
    const int iterations=argc>4?std::stoi(argv[4]):8,substeps=argc>5?std::stoi(argv[5]):1;
    const bool awake=argc>6 && std::string(argv[6])=="awake";
    const std::string mode=argc>7?argv[7]:"optimized";
    const bool profile = argc > 8 && std::string(argv[8]) == "profile";
    const bool quality_trace = argc > 8 && std::string(argv[8]) == "quality";
    const bool four = argc > 8 && std::string(argv[8]) == "box2d4";
    const int box_substeps = four ? 4 : substeps;
    if (argc > 9 || (argc == 9 && !profile && !quality_trace && !four))
        throw std::invalid_argument("expected optional profile, quality or box2d4 flag");
    if (quality_trace) std::fputs("quality,engine,scenario,round,iterations,substeps,max_floor_m,max_dynamic_pair_m\n", stderr);
    if (profile) std::fputs("profile,scenario,mode,round,detection_ms,position_ms,velocity_ms,ccd_ms,color_ms,pack_ms,color_builds,reused_edges,colored_contacts,packets,mixed_packets,position_clamps,projection_sweeps,toi_impacts,toi_refresh_windows,toi_refresh_frame_rate,detection_passes\n", stderr);
    if(frames<1||frames>20000||count<1||count>10000||iterations<1||substeps<1||substeps>16 ||
       (mode!="optimized"&&mode!="baseline"&&mode!="soft"&&mode!="simd"&&mode!="parallel"&&mode!="anchors"&&
        mode!="colored"&&mode!="double_detect"&&mode!="adaptive"&&mode!="priority"&&mode!="compact"&&
        mode!="scheduled"&&mode!="strict"&&mode!="bullets_only"&&mode!="pos3"&&mode!="lightweight"&&mode!="tgs"&&mode!="tgs60"))
        throw std::invalid_argument("invalid arguments");
    std::fprintf(stderr,"compiler=%s config=%s box2d=3.2.0 source_sha256=%s butter_sha256=%s dt=1/60 warmup=60 (sleep_stack=300)\n",
        BUTTER_COMPILER,BUTTER_BUILD_CONFIG,BUTTER_BOX2D_HASH,BUTTER_SOURCE_HASH);
    std::fprintf(stderr,"Butter position iterations depend on mode and joint budget; Box2D iterations=0 means N/A, native substeps=%d, workers=1.\n", box_substeps);
    std::fprintf(stderr,"cpp_new excludes aligned allocation, malloc and Box2D C allocations; CCD limits unavailable for Box2D.\n");
    std::fprintf(stderr,"Quality gates: floor<=25mm, fast wall<=1mm, joint<=50mm, stack height error<=0.5m.\n");
    std::puts("engine,mode,scenario,round,bodies,frames,iterations,substeps,activity,mean_ms,p50_ms,p95_ms,p99_ms,max_ms,max_penetration_m,max_joint_gap_m,final_top_error_m,awake_body_steps,cpp_new_calls,cpp_new_bytes,ccd_limits,query_checksum,max_speed,measured_simulation_s,quality_pass,velocity_constraint_visits_saved");
    bool found = false;
    const std::vector<std::string> core_names{"stack","mass_ratio","chain","fast","obstacles","queries","free","circles"};
    const std::vector<std::string> ext_names{"circle_pile","box_pile","queries_grid","sleep_stack"};
    std::vector<std::string> run_list;
    if (selected == "all") run_list = core_names;
    else if (selected == "extended") run_list = ext_names;
    else {
        for (const auto &n : core_names) if (n == selected) run_list.push_back(n);
        for (const auto &n : ext_names) if (n == selected) run_list.push_back(n);
    }
    for(const std::string &name : run_list) {
        found = true;
        const auto s=scene(name,count);
        for(int round=0;round<3;++round) {
            if(round%2==0) run<Butter>(s,"Butter",frames,iterations,substeps,awake,mode,round,profile,quality_trace);
            run<Box2D>(s,"Box2D-3.2.0",frames,0,box_substeps,awake,mode,round,profile,quality_trace);
            if(round%2!=0) run<Butter>(s,"Butter",frames,iterations,substeps,awake,mode,round,profile,quality_trace);
        }
    }
    if (!found) throw std::invalid_argument("unknown scenario");
    return 0;
} catch(const std::exception &e) { std::fprintf(stderr,"FAIL %s\n",e.what()); return 1; }
