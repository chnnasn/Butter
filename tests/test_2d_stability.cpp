#include <butter/physics2d/butter2d.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace butter::physics2d;
static void require(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}
static void falling(int count, bool boxes, bool stack, int layers = 5, bool must_sleep = true) {
    World::Config cfg;
    cfg.solver_iterations = 8;
    World w(cfg);
    w.create_body()
        .static_body()
        .at(0, -0.05f)
        .box(2000, 0.05f)
        .friction(.6f)
        .restitution(0)
        .build();
    std::vector<Body *> bodies;
    for (int i = 0; i < count; ++i) {
        int columns = stack ? count / layers : count;
        int column = i % columns, row = i / columns;
        auto builder = w.create_body()
                           .at(float(column) * 1.1f - float(columns) * .55f, 1.0f + row * 1.05f)
                           .friction(.6f)
                           .restitution(0);
        if (boxes)
            builder.box(.5f, .5f);
        else
            builder.circle(.5f);
        bodies.push_back(&builder.build());
    }
    auto &clock = w.create_body().kinematic().at(-2200, 0).velocity(3, 0).build();
    int limits = 0;
    std::size_t warm = 0, zero_repeats = 0, persistent = 0;
    int first_sleep = -1, late_limits = 0;
    float min_bottom = 100;
    int frames = stack ? 600 : 360;
    for (int f = 0; f < frames; ++f) {
        w.step();
        limits += w.ccd_statistics().limited;
        warm += w.step_statistics().warm_started_points;
        zero_repeats += w.ccd_statistics().zero_time_repeats;
        persistent += w.ccd_statistics().persistent_contacts;
        if (f >= frames - 60)
            late_limits += w.ccd_statistics().limited;
        bool all_sleeping = true;
        for (auto *b : bodies) {
            all_sleeping &= b->sleeping;
            auto bounds = compute_aabb(b->shape, b->transform);
            min_bottom = std::min(min_bottom, bounds.min.y);
            if (bounds.min.y < -.025f || !std::isfinite(b->transform.position.y)) {
                std::cerr << "first error count=" << count << " frame=" << f
                          << " y=" << b->transform.position.y << " bottom=" << bounds.min.y
                          << " vy=" << b->velocity.y << " angle=" << b->transform.angle << '\n';
                throw std::runtime_error("body penetrated floor");
            }
        }
        if (all_sleeping && first_sleep < 0)
            first_sleep = f;
    }
    int asleep = 0;
    float speed = 0;
    for (auto *b : bodies) {
        asleep += b->sleeping;
        speed = std::max(speed, b->velocity.length());
    }
    std::cout << (boxes ? "boxes" : "circles") << " count=" << count << " stack=" << stack
              << " sleeping=" << asleep << " limits=" << limits << " bottom=" << min_bottom
              << " speed=" << speed << " warm=" << warm << " zero_repeats=" << zero_repeats
              << " persistent=" << persistent << " first_sleep=" << first_sleep << std::endl;
    require(std::abs(w.simulation_time() - frames / 60.0) < 1e-4, "world clock lost time");
    require(std::abs((clock.transform.position.x + 2200) - frames * .05f) < .08f,
            "unrelated motion lost time");
    if (must_sleep) {
        require(asleep == count, "landings failed to sleep");
        require(late_limits == 0, "resting stack still triggers CCD protection");
    }
    if (!stack)
        require(limits == 0, "simple landings required CCD fallback");
}
static void low_stack() {
    World::Config cfg;
    cfg.solver_iterations = 8;
    World w(cfg);
    w.create_body().static_body().at(0, -.05f).box(10, .05f).friction(.6f).build();
    std::vector<Body *> boxes;
    for (int i = 0; i < 5; ++i)
        boxes.push_back(&w.create_body()
                             .at(0, .5f + i * 1.01f)
                             .box(.5f, .5f)
                             .friction(.6f)
                             .restitution(0)
                             .build());
    for (int i = 0; i < 900; ++i)
        w.step();
    std::vector<Transform> settled;
    int asleep = 0;
    for (auto b : boxes) {
        settled.push_back(b->transform);
        asleep += b->sleeping;
    }
    std::cout << "low stack sleeping=" << asleep << " base=" << boxes[0]->transform.position.y
              << std::endl;
    require(asleep == 5, "low stack failed to sleep");
    for (int i = 0; i < 1800; ++i)
        w.step();
    for (int i = 0; i < 5; ++i) {
        require((boxes[i]->transform.position - settled[i].position).length() < .001f,
                "resting stack drifted");
        require(std::abs(boxes[i]->transform.angle - settled[i].angle) < .001f,
                "resting stack jittered");
        require(boxes[i]->velocity.length() < .001f && std::abs(boxes[i]->angular_velocity) < .001f,
                "sleep residual velocity");
        require(boxes[i]->transform.position.y > .48f + i * .98f, "low stack sank or collapsed");
    }
    boxes.back()->wake();
    boxes.back()->velocity.x = 2;
    w.step();
    for (auto b : boxes)
        require(!b->sleeping, "wake did not propagate through island");
}
static void staggered_column() {
    World w;
    std::vector<Body *> boxes(24);
    // Create the column from top to bottom, with alternating overhangs and
    // air gaps. A speculative contact must not suspend the falling layers.
    for (int i = 23; i >= 0; --i) {
        boxes[i] = &w.create_body()
                        .at(i % 2 ? .2f : -.2f, .55f + 1.04f * i)
                        .box(.5f, .5f).mass(1.f + i % 3).restitution(0).build();
    }
    w.create_body().static_body().at(0, -.5f).box(5, .5f).restitution(0).build();
    std::size_t solves = 0;
    for (int i = 0; i < 180; ++i) {
        w.step();
        solves += w.step_statistics().direct_stack_solves;
    }
    require(solves > 0, "no direct solve for supported column");
    for (int i = 0; i < 24; ++i) {
        require(boxes[i]->sleeping, "staggered column did not settle");
        require(std::abs(boxes[i]->transform.position.y - (.5f + i)) < .001f,
                "column compressed or suspended above a gap");
        require(std::abs(boxes[i]->transform.angle) < .0001f, "unbalanced support torque");
    }
    boxes.back()->wake();
    boxes.back()->velocity.x = 3;
    w.step();
    require(w.step_statistics().direct_stack_solves == 0 && boxes.back()->velocity.x > 1,
            "direct solve suppressed lateral motion");
    require(!boxes.front()->sleeping, "push failed to wake base");
}

static void support_loads() {
    World::Config config;
    config.gravity = {0, -12};
    config.solver_iterations = 1;
    World w(config);
    auto &floor = w.create_body().static_body().at(0, -.5f).box(10, .5f).restitution(0).build();
    auto &lower = w.create_body().at(0, .5f).box(.5f, .5f).mass(2).restitution(0).build();
    auto &upper = w.create_body().at(.25f, 1.5f).box(.5f, .5f).mass(3).restitution(0).build();
    lower.linear_damping = upper.linear_damping = 0;
    // An unrelated moving contact in the same world must still be solved.
    auto &ball = w.create_body().at(5, .5f).circle(.5f).velocity(0, -1).restitution(0).build();
    float base = 0, top = 0;
    w.on_post_solve = [&](const World::PostSolveContact &c) {
        if (c.body_a != &lower && c.body_b != &lower) return;
        require(c.tangent_impulse == 0, "spurious friction in balanced stack");
        if (c.body_a == &floor || c.body_b == &floor) base = c.normal_impulse;
        else top = c.normal_impulse;
    };
    w.step();
    require(w.step_statistics().direct_stack_solves == 1, "expected one supported stack");
    require(std::abs(base - 1.f) < 1e-5f && std::abs(top - .6f) < 1e-5f,
            "incorrect support impulses in post-solve callback");
    require(std::abs(ball.velocity.y) < .001f, "unrelated island missed iterative solve");
}

static void unsupported_overhang() {
    // The top COM lies outside the overlap. No pair of positive impulses can
    // balance it. The tentative solve must leave the iterative path untouched.
    auto simulate = [](bool direct) {
        World::Config config;
        config.direct_stack_solver = direct;
        World w(config);
        w.create_body().static_body().at(0, -.5f).box(5, .5f).build();
        w.create_body().at(0, .5f).box(.5f, .5f).restitution(0).build();
        auto &top = w.create_body().at(.8f, 1.5f).box(.5f, .5f).restitution(0).build();
        for (int i = 0; i < 30; ++i) {
            w.step();
            require(!w.step_statistics().direct_stack_solves, "overhang accepted a tensile impulse");
        }
        return top.transform;
    };
    const auto reference = simulate(false), actual = simulate(true);
    require(std::abs(actual.angle) > .05f, "unsupported overhang failed to tip");
    require(reference.angle == actual.angle && (reference.position - actual.position).length() == 0,
            "rejected stack altered iterative result");
}

int main(int argc, char **) try {
    if (argc > 1) {
        falling(500, true, true, 25, false);
        falling(1000, true, true, 50, false);
        return 0;
    }
    for (int n : {100, 500, 1000})
        falling(n, false, false);
    for (int n : {500, 1000})
        falling(n, true, false);
    staggered_column();
    support_loads();
    unsupported_overhang();
    low_stack();
    for (int n : {500, 1000})
        falling(n, true, true);
    return 0;
} catch (const std::exception &e) {
    std::cerr << "FAIL " << e.what() << '\n';
    return 1;
}
