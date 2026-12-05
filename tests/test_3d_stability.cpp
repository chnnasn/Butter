#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

static void test_box_manifold_and_stack() {
    // 1. Direct 4-point box-box manifold check.
    const Box unit{{0.5f, 0.5f, 0.5f}};
    const Manifold m = collide(Shape{unit}, Transform{{0, 0, 0}, Quat::identity()},
                               Shape{unit}, Transform{{0, 0.95f, 0}, Quat::identity()});
    assert(m.count == 4);
    assert(m.normal.y > 0.99f);

    // 2. 5-box vertical 3D stack stability with high_stability() preset.
    World world(World::Config::high_stability());
    world.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).friction(0.6f).build();
    std::vector<Body *> boxes;
    for (int i = 0; i < 5; ++i) {
        boxes.push_back(&world.create_body()
                             .dynamic()
                             .at(0, 0.5f + float(i) * 1.0f, 0)
                             .box(0.5f, 0.5f, 0.5f)
                             .mass(1.0f)
                             .friction(0.6f)
                             .build());
    }
    for (int step = 0; step < 180; ++step)
        world.step(1.0f / 60.0f);

    for (int i = 0; i < 5; ++i) {
        const float expected_y = 0.5f + float(i) * 1.0f;
        assert(std::abs(boxes[i]->transform.position.y - expected_y) < 0.08f);
        assert(std::abs(boxes[i]->transform.position.x) < 0.1f);
        assert(std::abs(boxes[i]->transform.position.z) < 0.1f);
    }
    assert(world.step_statistics().warm_started_points > 0 || world.step_statistics().stationary_steps > 0);
}

static void test_loaded_stacks(World::Config cfg, int layers, bool pyramid, bool heavy) {
    World world(cfg);
    world.create_body().static_body().at(0, -0.5f, 0).box(30, 0.5f, 30).build();
    std::vector<Body *> boxes;
    std::vector<Vec3> positions;
    for (int row = 0; row < layers; ++row) {
        const int width = pyramid ? layers - row : 1;
        for (int z = 0; z < width; ++z) {
            for (int x = 0; x < width; ++x) {
                const Vec3 start{float(x) - 0.5f * (width - 1), row + 0.5f, float(z) - 0.5f * (width - 1)};
                boxes.push_back(&world.create_body().at(start).box(0.5f, 0.5f, 0.5f)
                    .mass(heavy && row + 1 == layers ? 50.0f : 1.0f).build());
                positions.push_back(start);
            }
        }
    }
    for (int step = 0; step < 3600; ++step) {
        world.step(1.0f / 60.0f);
        for (std::size_t i = 0; i < boxes.size(); ++i) {
            assert((boxes[i]->transform.position - positions[i]).length() < 0.15f);
        }
    }
    for (auto *box : boxes) assert(box->sleeping);
    Body &top = *boxes.back();
    const float resting_y = top.transform.position.y;
    top.apply_impulse({0, 2 * top.mass, 0});
    world.step();
    assert(!top.sleeping && top.transform.position.y > resting_y + 0.01f);
}

static void test_gyroscopic_precession() {
    World::Config cfg;
    cfg.gravity = {};
    World w(cfg);
    Body &b = w.create_body().box(1, 0.3f, 0.2f).angular_velocity(8, 4, 2).damping(0, 0).build();
    auto energy = [&] {
        const Vec3 omega = quat_inv_rotate(b.transform.rotation, b.angular_velocity);
        return omega.dot(b.inertia * omega) / 2;
    };
    const float initial = energy();
    for (int i = 0; i < 240; ++i) w.step(1.0f / 240);
    assert((b.angular_velocity - Vec3{8, 4, 2}).length() > 0.5f);
    assert(energy() <= initial * 1.01f && energy() > initial * 0.8f);
}

int main() {
    for (auto cfg : {World::Config::game_default(), World::Config::high_stability()}) {
        test_loaded_stacks(cfg, 20, false, false);
        test_loaded_stacks(cfg, 4, true, false);
        test_loaded_stacks(cfg, 2, false, true);
    }
    test_gyroscopic_precession();
    test_box_manifold_and_stack();
}
