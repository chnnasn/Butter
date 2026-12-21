# Butter Physics Engine Quickstart / 快速入门

Butter is a C++20, header-only, zero-dependency 2D & 3D game physics engine (MIT license) with optional SIMD, multithreading, C ABI, and C# bindings.

Butter 是一个基于 C++20、Header-only、零强制运行时依赖的通用 2D/3D 游戏物理引擎（MIT 协议），提供可选 SIMD、多线程、C ABI 与 C# 绑定。

## CMake Integration / CMake 接入

```cmake
add_subdirectory(Butter)
target_link_libraries(my_app PRIVATE
    butter::physics2d   # or butter::physics3d / butter::butter
    butter::character3d # optional modular interface target
    butter::vehicle     # optional extensions
)
```

## Minimal 2D & 3D Example / 最小 2D 与 3D 示例

```cpp
#include <butter/butter.h>

int main() {
    butter::physics2d::World w2;
    w2.create_body().static_body().at(0, -0.5f).box(20, 0.5f).build();
    auto &ball = w2.create_body().dynamic().at(0, 5).circle(0.5f).build();
    for (int i = 0; i < 60; ++i) w2.step(1.0f / 60.0f);

    butter::physics3d::World w3;
    w3.create_body().static_body().at(0, -0.5f, 0).box(20, 0.5f, 20).build();
    auto &box = w3.create_body().dynamic().at(0, 5, 0).box(0.5f, 0.5f, 0.5f).build();
    for (int i = 0; i < 60; ++i) w3.step(1.0f / 60.0f);
}
```
