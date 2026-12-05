#include <butter/butter.h>

#include <cassert>
#include <cmath>
#include <vector>

using namespace butter::physics3d;

int main() {
    Manifold contact;
    auto intersect = [&](const Shape &a, const Transform &ta, const Shape &b, const Transform &tb) {
        contact = collide(a, ta, b, tb);
        return contact.count != 0;
    };

    Capsule capsule{0.25f, 1.0f};
    Box box{{0.5f, 0.5f, 0.5f}};
    assert(intersect(capsule, Transform{{0, 0, 0}},
                     box, Transform{{0.6f, 0, 0}}));
    assert(contact.points[0].penetration > 0.0f);
    assert(!intersect(capsule, Transform{{0, 0, 0}},
                      box, Transform{{2.0f, 0, 0}}));
    Capsule other_capsule{0.2f, 0.5f};
    assert(intersect(capsule, Transform{{0, 0, 0}},
                     other_capsule, Transform{{0.35f, 0.1f, 0}}));
    assert(!intersect(capsule, Transform{{0, 0, 0}},
                      other_capsule, Transform{{2.0f, 0, 0}}));

    const std::vector<Vec3> tetra{
        {0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    Convex convex_a(tetra);
    Convex convex_b(tetra);
    assert(intersect(convex_a, Transform{{0, 0, 0}},
                     convex_b, Transform{{0.25f, 0.25f, 0.25f}}));
    assert(contact.points[0].penetration > 0.01f);
    assert(contact.normal.x > 0.0f && contact.normal.y > 0.0f &&
           contact.normal.z > 0.0f);
    assert(!intersect(convex_a, Transform{{0, 0, 0}},
                      convex_b, Transform{{3, 3, 3}}));
    assert(intersect(convex_a, Transform::identity(),
                     convex_b, Transform{{1, 0, 0}}));
    assert(!intersect(convex_a, Transform::identity(),
                      convex_b, Transform{{1.001f, 0, 0}}));

    Sphere convex_sphere(0.12f);
    assert(intersect(convex_a, Transform::identity(),
                     convex_sphere, Transform{{0.3f, 0.3f, 0.3f}}));
    assert(!intersect(convex_a, Transform::identity(),
                      convex_sphere, Transform{{2, 2, 2}}));
    // Coincident convex centers use a deterministic fallback search direction.
    assert(intersect(convex_a, Transform::identity(),
                     convex_b, Transform::identity()));

    Box ground_box{{10.0f, 0.5f, 10.0f}};
    assert(intersect(convex_a, Transform{{0, 0.4f, 0}},
                     ground_box, Transform::identity()));
    assert(contact.normal.y < 0.0f && contact.points[0].penetration > 0.0f);

    const std::vector<Vec3> vertices{{-2, 0, -2}, {2, 0, -2},
                                     {2, 0, 2}, {-2, 0, 2}};
    const std::vector<Mesh::Triangle> triangles{{0, 1, 2}, {0, 2, 3}};
    Mesh mesh(vertices, triangles);
    Sphere sphere(0.5f);
    assert(intersect(sphere, Transform{{0, 0.25f, 0}},
                     mesh, Transform::identity()));
    assert(!intersect(sphere, Transform{{0, 2, 0}},
                      mesh, Transform::identity()));

    assert(intersect(box, Transform{{0, 0.25f, 0}},
                     mesh, Transform::identity()));
    assert(contact.points[0].penetration > 0.0f);
    assert(intersect(mesh, Transform::identity(),
                     box, Transform{{0, 0.25f, 0}}));

    // The mesh narrow phase also handles a finite capsule segment, not just
    // its bounding sphere.  This capsule crosses the indexed triangle plane.
    Capsule mesh_capsule{0.15f, 0.5f};
    assert(intersect(mesh_capsule, Transform{{0, 0, 0}},
                     mesh, Transform::identity()));
    assert(!intersect(mesh_capsule, Transform{{3, 0, 0}},
                      mesh, Transform::identity()));

    // A long segment can run parallel to a triangle plane with both segment
    // endpoints outside the triangle's footprint. The interior projection is
    // still the closest pair and must be considered by capsule-mesh.
    Capsule parallel_capsule{0.15f, 3.0f};
    const Quat rotate_to_x = Quat::from_axis_angle({0, 0, 1},
                                                    1.57079632679f);
    assert(intersect(parallel_capsule,
                     Transform{{0, 0.1f, 0}, rotate_to_x},
                          Mesh({{-1, 0, -1}, {1, 0, -1},
                                        {0, 0, 1}},
                                       {{0, 1, 2}}),
                          Transform::identity()));

    // Convex-vs-mesh uses support mapping against every triangle rather than
    // falling back to the mesh AABB.
    assert(intersect(convex_a, Transform{{0.2f, -0.1f, 0.2f}},
                     mesh, Transform::identity()));
    assert(contact.points[0].penetration > 0.0f);
    assert(!intersect(convex_a, Transform{{0, 3, 0}},
                      mesh, Transform::identity()));

    // Indexed mesh pairs use triangle SAT and preserve coplanar contact.
    const std::vector<Vec3> shifted_vertices{{-1.5f, 0, -1.5f},
                                              {2.5f, 0, -1.5f},
                                              {2.5f, 0, 2.5f},
                                              {-1.5f, 0, 2.5f}};
    Mesh shifted_mesh(shifted_vertices, triangles);
    assert(intersect(mesh, Transform::identity(),
                     shifted_mesh, Transform::identity()));
    assert(!intersect(mesh, Transform{{0, 0, 10}},
                      shifted_mesh, Transform::identity()));

    Mesh invalid_mesh({{0, 0, 0}, {1, 0, 0}, {2, 0, 0}},
                              {{0, 1, 2}});
    assert(!intersect(sphere, Transform::identity(),
                      invalid_mesh, Transform::identity()));

    Convex empty_convex;
    assert(!intersect(empty_convex, Transform::identity(),
                      sphere, Transform::identity()));

    // A point cloud is interpreted as its actual convex hull. Check a cube
    // hull against spheres at several outside/inside positions so GJK does
    // not silently regress to an AABB overlap test.
    const std::vector<Vec3> cube_points{
        {-1, -1, -1}, {1, -1, -1}, {-1, 1, -1}, {1, 1, -1},
        {-1, -1, 1},  {1, -1, 1},  {-1, 1, 1},  {1, 1, 1}};
    Convex cube_hull(cube_points);
    Sphere probe(0.2f);
    for (int ix = -3; ix <= 3; ++ix) {
        for (int iy = -2; iy <= 2; ++iy) {
            for (int iz = -3; iz <= 3; ++iz) {
                const Vec3 position{ix * 0.6f, iy * 0.6f, iz * 0.6f};
                const float dx = std::max(0.0f, std::abs(position.x) - 1.0f);
                const float dy = std::max(0.0f, std::abs(position.y) - 1.0f);
                const float dz = std::max(0.0f, std::abs(position.z) - 1.0f);
                const bool expected = std::sqrt(dx * dx + dy * dy + dz * dz) <= 0.20001f;
                const bool hit = intersect(cube_hull, Transform::identity(),
                                                probe, Transform{position});
                assert(hit == expected);
            }
        }
    }
    assert(!intersect(empty_convex, Transform{{0, 0, 10}},
                      sphere, Transform{{0, 0, 10}}));

    // A 2-D convex hull lying on a mesh surface should still be treated as a
    // touching/overlapping pair; the GJK fallback must not require a 3-D
    // tetrahedral hull.
    Convex flat_convex({{-0.5f, 0, -0.5f}, {0.8f, 0, -0.5f},
                                {0.8f, 0, 0.8f}, {-0.5f, 0, 0.8f}});
    assert(intersect(flat_convex, Transform::identity(),
                     mesh, Transform::identity()));
    assert(!intersect(flat_convex, Transform{{5, 0, 0}},
                      mesh, Transform::identity()));
    assert(!intersect(flat_convex, Transform{{0, 0.01f, 0}},
                      mesh, Transform::identity()));

    // The triangle proxy used by convex-mesh GJK carries its world centroid
    // in the transform, so translated meshes must not be tested against the
    // origin by the centre-direction fallback.
    assert(intersect(convex_a, Transform{{100.2f, -0.1f, 100.2f}},
                     mesh, Transform{{100, 0, 100}}));

    // Convex point clouds need not be centred at the body origin.  The
    // contact normal follows the actual hull centres, not the body positions.
    Convex offset_hull({{10, 0, 0}, {11, 0, 0},
                                {10, 1, 0}, {10, 0, 1}});
    assert(intersect(offset_hull, Transform::identity(),
                     convex_a, Transform{{9.5f, 0, 0}}));
    assert(contact.normal.x < -0.5f);

    Convex line_hull({{-1, 0, 0}, {1, 0, 0}, {1, 0, 0}});
    assert(intersect(line_hull, Transform::identity(),
                     sphere, Transform{{0, 0.4f, 0}}));
    assert(!intersect(line_hull, Transform::identity(),
                      sphere, Transform{{0, 1.0f, 0}}));

    // Collider offsets live in body-local space.  A rotated body must rotate
    // the offset translation for both narrow phase and broad-phase AABBs.
    Sphere offset_sphere(0.25f);
    const Transform local_offset{{1, 0, 0}};
    const Quat quarter_turn = Quat::from_axis_angle({0, 0, 1}, 1.57079632679f);
    assert(intersect(offset_sphere, compose_transform(Transform{{0, 0, 0}, quarter_turn}, local_offset),
                     sphere, Transform{{0, 1, 0}}));
    const AABB offset_bounds = compute_aabb(offset_sphere,
        compose_transform(Transform{{0, 0, 0}, quarter_turn}, local_offset));
    assert(offset_bounds.center().y > 0.9f &&
           std::abs(offset_bounds.center().x) < 1.0e-4f);

    Box rotated_box{{1.0f, 2.0f, 3.0f}};
    const AABB rotated_bounds = compute_aabb(rotated_box,
        Transform{{0, 0, 0}, quarter_turn});
    assert(std::abs(rotated_bounds.extents().x - 4.0f) < 1.0e-4f);
    assert(std::abs(rotated_bounds.extents().y - 2.0f) < 1.0e-4f);
    assert(std::abs(rotated_bounds.extents().z - 6.0f) < 1.0e-4f);

    // A sphere exactly on a mesh plane gets a deterministic A->B normal even
    // when the triangle winding is reversed.
    Mesh reversed_mesh({{-1, 0, -1}, {1, 0, -1}, {0, 0, 1}},
                               {{0, 2, 1}});
    assert(intersect(sphere, Transform{{0, 0, 0}},
                     reversed_mesh, Transform::identity()));
    assert(contact.normal.y > 0.0f);

    // Large indexed mesh exercises the internal BVH for all narrow-phase pairs
    // and triangle-accurate raycasts (not just the coarse mesh AABB).
    constexpr int grid = 32;
    std::vector<Vec3> terrain_verts;
    terrain_verts.reserve((grid + 1) * (grid + 1));
    for (int gz = 0; gz <= grid; ++gz) {
        for (int gx = 0; gx <= grid; ++gx) {
            const float x = static_cast<float>(gx - grid / 2);
            const float z = static_cast<float>(gz - grid / 2);
            // Bowl surface: y = 0 at center, rising toward the outer rim (y = 4 at rim).
            const float r2 = (x * x + z * z) / static_cast<float>((grid / 2) * (grid / 2));
            terrain_verts.push_back({x, 2.0f * r2, z});
        }
    }
    std::vector<Mesh::Triangle> terrain_tris;
    terrain_tris.reserve(grid * grid * 2);
    for (int gz = 0; gz < grid; ++gz) {
        for (int gx = 0; gx < grid; ++gx) {
            const std::uint32_t v00 = static_cast<std::uint32_t>(gz * (grid + 1) + gx);
            const std::uint32_t v10 = v00 + 1;
            const std::uint32_t v01 = v00 + (grid + 1);
            const std::uint32_t v11 = v01 + 1;
            terrain_tris.push_back({v00, v01, v10});
            terrain_tris.push_back({v10, v01, v11});
        }
    }
    Mesh terrain(terrain_verts, terrain_tris);
    assert(terrain.bvh.size() > 64);

    // Sphere touching the bowl center at y=0 hits; sphere hovering above center at y=1.5
    // (still inside the bowl's coarse AABB y in [0, 4]!) must NOT hit.
    assert(intersect(sphere, Transform{{0, 0.3f, 0}},
                     terrain, Transform::identity()));
    assert(!intersect(sphere, Transform{{0, 1.5f, 0}},
                      terrain, Transform::identity()));

    // Ray straight down into the bowl center must hit the actual triangle at y=0
    // (distance = 10.0), NOT the coarse AABB top at y=4 (distance = 6.0).
    World mesh_ray_world;
    mesh_ray_world.create_body().static_body()
        .mesh(terrain_verts, terrain_tris).build();
    const auto mesh_hit = mesh_ray_world.raycast({0, 10, 0}, {0, -1, 0}, 20.0f);
    assert(mesh_hit.has_value());
    assert(std::abs(mesh_hit->distance - 10.0f) < 0.05f);
    assert(mesh_hit->normal.y > 0.9f);
    return 0;
}
