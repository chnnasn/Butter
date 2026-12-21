#include <butter/physics3d/butter3d.h>
#include <cassert>
#include <cmath>

using namespace butter::physics3d;

static void translation_locks() {
    World world;
    auto &b = world.create_body().at(1, 2, 3).sphere(.5f).mass(1)
        .velocity(2, 3, 4).lock_translation(true, true, false).build();
    assert(b.velocity == Vec3(0, 0, 4));
    b.apply_impulse({1, 2, 3});
    b.apply_impulse_at_point({1, 0, 0}, {1, 3, 3});
    assert(b.velocity == Vec3(0, 0, 7) && b.angular_velocity.z < 0);
    b.apply_force({100, 200, 1});
    b.velocity.y = -10;
    for (int i = 0; i < 30; ++i) world.step(1.f / 60);
    assert(b.transform.position.x == 1 && b.transform.position.y == 2 && b.transform.position.z > 5);
    b.lock_translation(false, false, true).set_velocity({2, 0, 1});
    assert(b.velocity.z == 0);
    world.step(1.f / 60);
    assert(b.transform.position.x > 1 && b.transform.position.y < 2);
}

static void constrained_ccd() {
    World w(World::Config::game_default());
    w.create_body().static_body().at(2, 0, 0).box(.05f, 4, 4).build();
    auto &b = w.create_body().bullet().sphere(.2f).velocity(240, 5, 0)
                  .lock_translation(false, true, true).build();
    w.step();
    assert(b.transform.position.x > 1.6f && b.transform.position.x < 1.8f);
    assert(b.transform.position.y == 0 && b.velocity.y == 0);
    auto &k = w.create_body().kinematic().at(0, 5, 0).lock_translation(true, false, true).build();
    k.velocity = {2, 3, 4};
    w.step();
    assert(k.transform.position.x == 0 && k.transform.position.z == 0 && k.transform.position.y > 5);
}

static void constrained_contacts_and_joints() {
    World::Config config;
    config.gravity = {};
    config.graph_colored_simd = true;
    World world(config);
    auto &center = world.create_body().sphere(.5f).lock_translation(true, false, true).build();
    auto &left = world.create_body().sphere(.5f).at(-.85f, 0, 0).velocity(2, 0, 0).build();
    world.create_body().sphere(.5f).at(0, 0, .9f).velocity(0, 0, -3).build();
    for (int i = 0; i < 15; ++i) world.step(1.f / 60);
    assert(center.transform.position.x == 0 && center.transform.position.z == 0);
    assert(center.velocity.x == 0 && center.velocity.z == 0 && left.transform.position.x < -.98f);

    auto &anchor = world.create_body().static_body().at(5, 0, 0).sphere(.1f).build();
    auto &bob = world.create_body().at(5, 2, 0).sphere(.1f).fixed_rotation()
        .lock_translation(true, false, true).build();
    world.add_ball_socket_joint_at(anchor, bob, {5, 0, 0});
    bob.set_position({6, 3, 0});
    for (int i = 0; i < 60; ++i) world.step(1.f / 60);
    assert(bob.transform.position.x == 6 && std::abs(bob.transform.position.y - 2) < .01f);
}

static void character_motion() {
    World world;
    world.create_body().static_body().box(10, .5f, 10).at(0, -.5f, 0).build();
    world.create_body().static_body().box(.1f, 2, 5).at(2, 2, 0).build();
    world.create_body().static_body().box(.1f, 2, 5).at(1, 2, 0).trigger().build();
    CharacterController c;
    c.position = {0, 4, 0};
    auto floor = c.move(world, {0, -8, 0});
    assert(floor.grounded && floor.ground_normal.y > .99f && std::abs(c.position.y - .9f) < .01f);
    auto slide = c.move(world, {4, 0, 2});
    assert(slide.sides && slide.grounded && std::abs(c.position.x - 1.55f) < .02f);
    assert(std::abs(c.position.z - 2) < .02f);
    world.create_body().static_body().box(5, .1f, 5).at(0, 3, 0).build();
    auto jump = c.move(world, {0, 4, 0});
    assert(jump.above && !jump.grounded && std::abs(c.position.y - 2) < .02f);
}

static void stairs() {
    World world;
    world.create_body().static_body().box(10, .5f, 10).at(0, -.5f, 0).build();
    auto &step = world.create_body().static_body().box(1, .12f, 2).at(2, .12f, 0).build();
    CharacterController c;
    c.position = {0, .9f, 0};
    auto r = c.move(world, {1.5f, 0, 0});
    assert(r.stepped && r.grounded && std::abs(c.position.y - 1.14f) < .01f);
    c.position = {0, .9f, 0};
    auto filtered = c.move(world, {1.5f, 0, 0}, nullptr,
                           [&](const Body &b, const Fixture *) { return &b != &step; });
    assert(!filtered.stepped && filtered.grounded && std::abs(c.position.y - .9f) < .01f);
}

static void sparse_static_updates() {
    World world(World::Config::game_default());
    Body *edited = nullptr;
    for (int i = 0; i < 10000; ++i) {
        auto &b = world.create_body().static_body().sphere(.4f)
                      .at(float(i % 100) * 2, 0, float(i / 100) * 2).build();
        if (i == 0) edited = &b;
    }
    assert(world.raycast({0, 2, 0}, {0, -1, 0}, 3));
    const auto checks = world.step_statistics().broadphase_bodies_checked;
    edited->set_position({-5, 0, 0});
    assert(!world.raycast({0, 2, 0}, {0, -1, 0}, 3));
    assert(world.step_statistics().broadphase_bodies_checked == checks + 1);
    auto hit = world.raycast({-5, 2, 0}, {0, -1, 0}, 3);
    assert(hit && hit->body_index == edited->slot);
    edited->set_type(BodyType::Kinematic).set_velocity({-60, 0, 0});
    world.step(1.f / 60);
    assert(world.raycast({-6, 2, 0}, {0, -1, 0}, 3));
    world.destroy_body(*edited);
    assert(!world.raycast({-6, 2, 0}, {0, -1, 0}, 3));
    assert(world.raycast({198, 2, 198}, {0, -1, 0}, 3));
}

static void fixture_filters_and_materials() {
    World world;
    auto &compound = world.create_empty_body().set_type(BodyType::Static);
    Fixture f;
    f.shape = Box{{.5f, .5f, .5f}};
    f.material.friction = .25f;
    f.collision_mask = 1;
    auto &first = world.add_fixture(compound, f);
    f.local.position.x = 3;
    f.material.friction = 1;
    f.collision_mask = 2;
    auto &second = world.add_fixture(compound, f);
    for (float x : {0.f, 3.f})
        world.create_body().at(x, .9f, 0).sphere(.5f).friction(1).build();
    int hits = 0;
    world.on_pre_solve = [&](World::PreSolveContact &c) {
        assert((c.fixture_a == &first || c.fixture_b == &first) && c.friction == .5f);
        ++hits;
    };
    world.step();
    assert(hits > 0);
    second.set_filter(1, 1);
    hits = 0;
    world.on_pre_solve = [&](World::PreSolveContact &c) {
        if (c.fixture_a == &second || c.fixture_b == &second) {
            assert(c.friction == 1);
            ++hits;
        }
    };
    world.step();
    assert(hits > 0);
}

static void slope_limit() {
    World world;
    world.create_body().static_body().box(3, .1f, 3).rotated(0, 0, .55f).build();
    CharacterController c;
    c.position = {0, 2, 0};
    c.max_slope_radians = .3f;
    auto steep = c.move(world, {0, -2, 0});
    assert(!steep.grounded && steep.sides);
    c.position = {0, 2, 0};
    c.max_slope_radians = .7f;
    auto gentle = c.move(world, {0, -2, 0});
    assert(gentle.grounded && gentle.ground_normal.y > .8f);
}

int main() {
    translation_locks();
    constrained_ccd();
    constrained_contacts_and_joints();
    character_motion();
    stairs();
    slope_limit();
    sparse_static_updates();
    fixture_filters_and_materials();
}
