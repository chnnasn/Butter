#include "butter/c_api/butter_c.h"
#include <cassert>
#include <cmath>
#include <cstring>
#include <string>

namespace {

void case_c_api_version() {
    const char *v = butter_version_string();
    assert(v != nullptr && std::strlen(v) >= 5);
}

void case_c_api_world2d_lifecycle_and_fall() {
    auto w = butter_world2d_create(0.0f, -9.81f);
    assert(w != nullptr);
    const ButterBodyHandle ground = butter_world2d_create_box(w, BUTTER_BODY_STATIC, 0.0f, -0.5f, 10.0f, 0.5f, 0.0f);
    const ButterBodyHandle ball = butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 0.0f, 3.0f, 0.5f, 1.0f);
    assert(ground != BUTTER_INVALID_BODY_HANDLE && ball != BUTTER_INVALID_BODY_HANDLE);
    assert(butter_world2d_is_body_valid(w, ground) == 1 && butter_world2d_is_body_valid(w, ball) == 1);
    for (int i = 0; i < 90; ++i)
        butter_world2d_step(w, 1.0f / 60.0f);
    ButterVec2 pos{};
    assert(butter_world2d_get_position(w, ball, &pos) == 1);
    assert(pos.y > 0.35f && pos.y < 0.7f);
    butter_world2d_destroy(w);
}

void case_c_api_world2d_raycast() {
    auto w = butter_world2d_create(0.0f, -9.81f);
    const ButterBodyHandle target = butter_world2d_create_box(w, BUTTER_BODY_STATIC, 5.0f, 0.0f, 0.5f, 0.5f, 0.0f);
    butter_world2d_step(w, 1.0f / 60.0f);
    const auto hit = butter_world2d_raycast(w, {0.0f, 0.0f}, {1.0f, 0.0f}, 10.0f);
    assert(hit.hit == 1 && hit.body_id == target);
    assert(std::abs(hit.distance - 4.5f) < 0.05f);
    butter_world2d_destroy(w);
}

void case_c_api_world2d_snapshot_rollback() {
    auto w = butter_world2d_create(0.0f, -9.81f);
    butter_world2d_create_box(w, BUTTER_BODY_STATIC, 0.0f, -0.5f, 10.0f, 0.5f, 0.0f);
    butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 0.0f, 4.0f, 0.5f, 1.0f);
    for (int i = 0; i < 15; ++i)
        butter_world2d_step(w, 1.0f / 60.0f);
    auto snap = butter_world2d_save_snapshot(w);
    assert(snap != nullptr);
    for (int i = 0; i < 20; ++i)
        butter_world2d_step(w, 1.0f / 60.0f);
    const uint64_t h1 = butter_world2d_state_hash(w);
    assert(butter_world2d_restore_snapshot(w, snap) == 1);
    for (int i = 0; i < 20; ++i)
        butter_world2d_step(w, 1.0f / 60.0f);
    assert(butter_world2d_state_hash(w) == h1);
    butter_snapshot_destroy(snap);
    butter_world2d_destroy(w);
}

void case_c_api_world2d_stale_handle_generation() {
    auto w = butter_world2d_create(0.0f, -9.81f);
    assert(butter_world2d_is_body_valid(w, BUTTER_INVALID_BODY_HANDLE) == 0);

    const ButterBodyHandle a = butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 1.0f, 2.0f, 0.5f, 1.0f);
    const ButterBodyHandle b = butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 5.0f, 6.0f, 0.5f, 1.0f);
    assert(a != BUTTER_INVALID_BODY_HANDLE && b != BUTTER_INVALID_BODY_HANDLE && a != b);

    auto snap = butter_world2d_save_snapshot(w);
    assert(butter_world2d_destroy_body(w, a) == 1);
    assert(butter_world2d_is_body_valid(w, a) == 0);
    assert(butter_world2d_destroy_body(w, a) == 0);

    // Reusing slot 0 must produce a distinct generational handle.
    const ButterBodyHandle c = butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 9.0f, 10.0f, 0.5f, 1.0f);
    assert(c != BUTTER_INVALID_BODY_HANDLE && c != a);
    assert((c & 0xffffffffull) == (a & 0xffffffffull));
    assert((c >> 32) != (a >> 32));

    // Stale handle `a` must be rejected by every query/mutation and never affect `c`.
    ButterVec2 pos{};
    ButterVec2 vel{};
    assert(butter_world2d_is_body_valid(w, a) == 0);
    assert(butter_world2d_get_position(w, a, &pos) == 0);
    assert(butter_world2d_set_position(w, a, {99.0f, 99.0f}) == 0);
    assert(butter_world2d_get_velocity(w, a, &vel) == 0);
    assert(butter_world2d_set_velocity(w, a, {99.0f, 99.0f}) == 0);
    assert(butter_world2d_destroy_body(w, a) == 0);

    // New handle `c` must remain valid and unaffected.
    assert(butter_world2d_is_body_valid(w, c) == 1);
    assert(butter_world2d_get_position(w, c, &pos) == 1);
    assert(std::abs(pos.x - 9.0f) < 1e-6f && std::abs(pos.y - 10.0f) < 1e-6f);

    // Snapshot taken before A was replaced by C must fail restore atomically.
    assert(butter_world2d_restore_snapshot(w, snap) == 0);
    assert(butter_world2d_get_position(w, b, &pos) == 1 && std::abs(pos.x - 5.0f) < 1e-6f);
    assert(butter_world2d_get_position(w, c, &pos) == 1 && std::abs(pos.x - 9.0f) < 1e-6f);

    butter_snapshot_destroy(snap);
    butter_world2d_destroy(w);
}

void case_c_api_world3d_lifecycle_and_fall() {
    auto w = butter_world3d_create(0.0f, -9.81f, 0.0f);
    assert(w != nullptr);
    const ButterBodyHandle ground = butter_world3d_create_box(w, BUTTER_BODY_STATIC, 0.0f, -0.5f, 0.0f, 10.0f, 0.5f, 10.0f, 0.0f);
    const ButterBodyHandle ball = butter_world3d_create_sphere(w, BUTTER_BODY_DYNAMIC, 0.0f, 3.0f, 0.0f, 0.5f, 1.0f);
    assert(ground != BUTTER_INVALID_BODY_HANDLE && ball != BUTTER_INVALID_BODY_HANDLE);
    for (int i = 0; i < 90; ++i)
        butter_world3d_step(w, 1.0f / 60.0f);
    ButterVec3 pos{};
    assert(butter_world3d_get_position(w, ball, &pos) == 1);
    assert(pos.y > 0.35f && pos.y < 0.7f);
    butter_world3d_destroy(w);
}

void case_c_api_world3d_raycast() {
    auto w = butter_world3d_create(0.0f, -9.81f, 0.0f);
    const ButterBodyHandle target = butter_world3d_create_box(w, BUTTER_BODY_STATIC, 5.0f, 0.0f, 0.0f, 0.5f, 0.5f, 0.5f, 0.0f);
    butter_world3d_step(w, 1.0f / 60.0f);
    const auto hit = butter_world3d_raycast(w, {0.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, 10.0f);
    assert(hit.hit == 1 && hit.body_id == target);
    assert(std::abs(hit.distance - 4.5f) < 0.05f);
    butter_world3d_destroy(w);
}

void case_c_api_world3d_snapshot_rollback() {
    auto w = butter_world3d_create(0.0f, -9.81f, 0.0f);
    butter_world3d_create_box(w, BUTTER_BODY_STATIC, 0.0f, -0.5f, 0.0f, 10.0f, 0.5f, 10.0f, 0.0f);
    butter_world3d_create_sphere(w, BUTTER_BODY_DYNAMIC, 0.0f, 4.0f, 0.0f, 0.5f, 1.0f);
    for (int i = 0; i < 15; ++i)
        butter_world3d_step(w, 1.0f / 60.0f);
    auto snap = butter_world3d_save_snapshot(w);
    assert(snap != nullptr);
    for (int i = 0; i < 20; ++i)
        butter_world3d_step(w, 1.0f / 60.0f);
    const uint64_t h1 = butter_world3d_state_hash(w);
    assert(butter_world3d_restore_snapshot(w, snap) == 1);
    for (int i = 0; i < 20; ++i)
        butter_world3d_step(w, 1.0f / 60.0f);
    assert(butter_world3d_state_hash(w) == h1);
    butter_snapshot_destroy(snap);
    butter_world3d_destroy(w);
}

void case_c_api_world3d_stale_handle_generation() {
    auto w = butter_world3d_create(0.0f, -9.81f, 0.0f);
    assert(butter_world3d_is_body_valid(w, BUTTER_INVALID_BODY_HANDLE) == 0);

    const ButterBodyHandle a = butter_world3d_create_sphere(w, BUTTER_BODY_DYNAMIC, 1.0f, 2.0f, 3.0f, 0.5f, 1.0f);
    const ButterBodyHandle b = butter_world3d_create_sphere(w, BUTTER_BODY_DYNAMIC, 5.0f, 6.0f, 7.0f, 0.5f, 1.0f);
    assert(a != BUTTER_INVALID_BODY_HANDLE && b != BUTTER_INVALID_BODY_HANDLE && a != b);

    auto snap = butter_world3d_save_snapshot(w);
    assert(butter_world3d_destroy_body(w, a) == 1);
    assert(butter_world3d_is_body_valid(w, a) == 0);
    assert(butter_world3d_destroy_body(w, a) == 0);

    const ButterBodyHandle c = butter_world3d_create_sphere(w, BUTTER_BODY_DYNAMIC, 9.0f, 10.0f, 11.0f, 0.5f, 1.0f);
    assert(c != BUTTER_INVALID_BODY_HANDLE && c != a);
    assert((c & 0xffffffffull) == (a & 0xffffffffull));
    assert((c >> 32) != (a >> 32));

    ButterVec3 pos{};
    ButterVec3 vel{};
    assert(butter_world3d_is_body_valid(w, a) == 0);
    assert(butter_world3d_get_position(w, a, &pos) == 0);
    assert(butter_world3d_set_position(w, a, {99.0f, 99.0f, 99.0f}) == 0);
    assert(butter_world3d_get_velocity(w, a, &vel) == 0);
    assert(butter_world3d_set_velocity(w, a, {99.0f, 99.0f, 99.0f}) == 0);
    assert(butter_world3d_destroy_body(w, a) == 0);

    assert(butter_world3d_is_body_valid(w, c) == 1);
    assert(butter_world3d_get_position(w, c, &pos) == 1);
    assert(std::abs(pos.x - 9.0f) < 1e-6f && std::abs(pos.y - 10.0f) < 1e-6f && std::abs(pos.z - 11.0f) < 1e-6f);

    assert(butter_world3d_restore_snapshot(w, snap) == 0);
    assert(butter_world3d_get_position(w, b, &pos) == 1 && std::abs(pos.x - 5.0f) < 1e-6f);
    assert(butter_world3d_get_position(w, c, &pos) == 1 && std::abs(pos.x - 9.0f) < 1e-6f);

    butter_snapshot_destroy(snap);
    butter_world3d_destroy(w);
}

void case_c_api_stats_and_destroy() {
    auto w = butter_world2d_create(0.0f, -9.81f);
    const ButterBodyHandle b = butter_world2d_create_circle(w, BUTTER_BODY_DYNAMIC, 0.0f, 2.0f, 0.5f, 1.0f);
    butter_world2d_set_velocity(w, b, {3.0f, 1.0f});
    ButterVec2 vel{};
    assert(butter_world2d_get_velocity(w, b, &vel) == 1 && std::abs(vel.x - 3.0f) < 1e-5f);
    butter_world2d_step(w, 1.0f / 60.0f);
    const auto st = butter_world2d_get_stats(w);
    assert(st.body_count == 1 && st.simulation_time > 0.0);
    assert(butter_world2d_destroy_body(w, b) == 1);
    assert(butter_world2d_get_stats(w).body_count == 0);
    butter_world2d_destroy(w);
}

} // namespace

int main(int argc, char **argv) {
    const std::string only = (argc >= 3 && std::string(argv[1]) == "--case") ? std::string(argv[2]) : std::string{};
    struct Entry { const char *name; void (*fn)(); };
    const Entry cases[] = {
        {"c_api_version", case_c_api_version},
        {"c_api_world2d_lifecycle_and_fall", case_c_api_world2d_lifecycle_and_fall},
        {"c_api_world2d_raycast", case_c_api_world2d_raycast},
        {"c_api_world2d_snapshot_rollback", case_c_api_world2d_snapshot_rollback},
        {"c_api_world2d_stale_handle_generation", case_c_api_world2d_stale_handle_generation},
        {"c_api_world3d_lifecycle_and_fall", case_c_api_world3d_lifecycle_and_fall},
        {"c_api_world3d_raycast", case_c_api_world3d_raycast},
        {"c_api_world3d_snapshot_rollback", case_c_api_world3d_snapshot_rollback},
        {"c_api_world3d_stale_handle_generation", case_c_api_world3d_stale_handle_generation},
        {"c_api_stats_and_destroy", case_c_api_stats_and_destroy},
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
