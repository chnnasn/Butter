#include <butter/physics3d/butter3d.h>

#include <chrono>
#include <iostream>

using namespace butter::physics3d;
using Clock = std::chrono::steady_clock;

int main() {
    const Shape sphere = Sphere{0.5f};
    const Shape box = Box{{1, 1, 1}};
    const Transform sphere_transform{{0, 1.2f, 0}};
    const Transform box_transform{{0, 0, 0}};
    std::size_t hits = 0;

    constexpr int iterations = 1'000'000;
    const auto start = Clock::now();
    for (int i = 0; i < iterations; ++i) {
        hits += collide(sphere, sphere_transform, box, box_transform).count > 0;
    }
    const auto end = Clock::now();

    const double seconds = std::chrono::duration<double>(end - start).count();
    std::cout << iterations << " sphere-box tests in " << seconds << " s ("
              << static_cast<double>(iterations) / seconds << " tests/s)\n";
    return hits == iterations ? 0 : 1;
}
