#include <butter/butter.h>

#include <iostream>

using namespace butter::physics3d;

static int failures = 0;

static void check(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAIL: " << message << "\n";
        ++failures;
    }
}

int main() {
    // A stationary overlap should produce one enter, not a fresh event every
    // fixed step. Destroying the other body must close the pair with exactly
    // one exit before the body is removed.
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};

        int enters = 0;
        int exits = 0;
        Body* trigger_body = nullptr;
        Body* other_body = nullptr;
        world.on_trigger = [&](Body &trigger, Body &other_body_arg, bool enter) {
            check(&trigger == trigger_body, "trigger callback identifies trigger body");
            check(&other_body_arg == other_body, "trigger callback identifies other body");
            if (enter) ++enters;
            else {
                check(world.locked(), "destruction callbacks cannot mutate the world recursively");
                check(world.alive(world.id(*other_body)), "destruction callback observes a live other body");
                ++exits;
            }
        };

        trigger_body = &world.create_body()
            .static_body()
            .at(0, 0, 0)
            .sphere(1.0f)
            .trigger(true)
            .build();
        other_body = &world.create_body()
            .dynamic()
            .at(0, 0, 0)
            .sphere(0.5f)
            .build();

        world.step();
        world.step();
        check(enters == 1, "overlap emits one enter event");
        check(exits == 0, "persistent overlap has no exit yet");

        world.destroy_body(*other_body);
        world.step();
        check(exits == 1, "destroyed body emits one trigger exit");
    }

    // Moving an overlapping body out of a trigger emits one exit, and moving
    // it back in starts a fresh enter.  Repeated separated steps stay quiet.
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        int enters = 0;
        int exits = 0;
        Body* other = nullptr;
        world.on_trigger = [&](Body &, Body &, bool enter) {
            if (enter) ++enters;
            else ++exits;
        };
        world.create_body().static_body().sphere(1.0f).trigger(true).build();
        other = &world.create_body().dynamic().sphere(0.5f).build();

        world.step();
        other->set_position({5, 0, 0});
        world.step();
        world.step();
        check(enters == 1 && exits == 1,
              "separation emits exactly one trigger exit");

        other->set_position({0, 0, 0});
        world.step();
        check(enters == 2 && exits == 1,
              "re-entry emits a fresh trigger enter");
    }

    // If only the second body owns the trigger collider, event direction must
    // still point at that body rather than following pair iteration order.
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        Body* trigger_body = nullptr;
        Body* other_body = nullptr;
        bool correctly_oriented = false;
        world.on_trigger = [&](Body &trigger, Body &other_body_arg, bool enter) {
            correctly_oriented = (&trigger == trigger_body &&
                                  &other_body_arg == other_body && enter);
        };

        other_body = &world.create_body()
            .static_body()
            .at(0, 0, 0)
            .sphere(1.0f)
            .build();
        trigger_body = &world.create_body()
            .dynamic()
            .at(0, 0, 0)
            .sphere(0.5f)
            .trigger(true)
            .build();

        world.step();
        check(correctly_oriented, "trigger event direction follows trigger material");
    }

    // Removing an unrelated slot can move the trigger to a smaller slot index.
    {
        World world;
        world.mutable_config().gravity = {};
        auto &unused = world.create_body().static_body().at(9, 0, 0).sphere(.5f).build();
        auto &solid = world.create_body().sphere(.5f).build();
        auto &sensor = world.create_body().static_body().sphere(1).trigger(true).build();
        int enters = 0, exits = 0;
        world.on_trigger = [&](Body &trigger, Body &other, bool enter) {
            check(&trigger == &sensor && &other == &solid, "slot remap preserves trigger ownership");
            if (enter) ++enters;
            else ++exits;
        };
        world.step();
        world.destroy_body(unused);
        world.step();
        solid.set_position({5, 0, 0});
        world.step();
        check(enters == 1 && exits == 1, "slot remap preserves the active overlap");
    }

    // Static trigger volumes should also observe static overlaps; the solid
    // static-static broad-phase cull must not suppress trigger pairs.
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        int directional_enters = 0;
        world.on_trigger = [&](Body &, Body &, bool enter) {
            if (enter) ++directional_enters;
        };
        world.create_body()
            .static_body()
            .at(0, 0, 0)
            .sphere(1.0f)
            .trigger(true)
            .build();
        world.create_body()
            .static_body()
            .at(0, 0, 0)
            .sphere(0.5f)
            .trigger(true)
            .build();
        world.step();
        check(directional_enters == 2,
              "both static trigger bodies receive directional enter events");
    }

    // Multiple substeps rebuild contacts during one call. Trigger state is
    // still edge-triggered rather than one enter per projection iteration.
    {
        World world;
        world.mutable_config().gravity = {0, 0, 0};
        world.mutable_config().solver_mode = SolverMode::PBD;
        world.mutable_config().substeps = 4;
        world.mutable_config().single_detect = false;
        int enters = 0;
        int exits = 0;
        world.on_trigger = [&](Body &, Body &, bool enter) {
            if (enter) ++enters;
            else ++exits;
        };
        world.create_body().static_body().sphere(1.0f).trigger(true).build();
        auto& body = world.create_body().dynamic().sphere(0.5f).build();
        world.step();
        world.step();
        check(enters == 1 && exits == 0,
              "Substep contact rebuilds do not duplicate trigger enter");
        body.set_position({5, 0, 0});
        world.step();
        check(exits == 1, "Substep trigger separation emits one exit");
    }

    if (failures == 0) {
        std::cout << "test_triggers: OK\n";
        return 0;
    }
    std::cerr << "test_triggers: " << failures << " failure(s)\n";
    return 1;
}
