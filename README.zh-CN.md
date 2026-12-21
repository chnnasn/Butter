# Butter

> **Butter** - Make Physics Smooth Again!
> 一个现代、灵活、符合直觉的 C++20 header-only 物理引擎。

[English](README.md)

## 简介

Butter 追求像 C#/TypeScript 一样流畅的 API，同时保持 C++ 的高性能和零开销抽象。

快速开始使用 `butter::physics3d`。2D 项目可单独引入 `butter::physics2d`。两套引擎的[实测结果](#2d-与-3d-基准)列在下方。

## 快速开始

```cpp
#include <butter/butter.h>
#include <iostream>

using namespace butter::physics3d;

int main() {
    World world;

    world.create_body()
        .static_body()
        .at(0, 0, 0)
        .box(50, 0.5f, 50)
        .friction(0.8f)
        .build();

    auto& ball = world.create_body()
        .dynamic()
        .at(0, 10, 0)
        .sphere(0.5f)
        .bounciness(0.7f)
        .build();

    for (int i = 0; i < 120; ++i) {
        world.step(1.0f / 60.0f);
        std::cout << ball.transform.position.y << "\n";
    }
}
```

## 2D 与 3D 基准

[最新配对复测](docs/benchmarks/2026-12-21/focus/README.md)覆盖 20 个场景，另列出 2D 公开字段检查的开销。可对照[上一轮动态树与求解器优化](docs/benchmarks/2026-12-21/dual/README.md)。下方图表保留这两轮之前的数据。

2026-12-21 在 Windows x64、Intel Core i7-14650HX、MSVC 19.50 Release 上复测 Butter。两个基准均固定在逻辑处理器 2 上串行运行。下表取三轮 P95 的中位数，单位为微秒，越低越快。查询按整批射线计时，其余场景按一个物理步计时。2D 对照为 Box2D 3.2.0，3D 对照为 Jolt 5.7.0。

| 维度 | 场景 | Butter P95 (µs) | 对照 P95 (µs) |
|---|---|---:|---:|
| 2D | 沿一排盒子重复投射同一条射线 100 次 | 13.1 | 18.2 |
| 2D | 网格中变换起点和角度的 100 条射线 | 27.9 | 18.0 |
| 2D | 1,000 个 100 m/s 的高速刚体 | 722.9 | 2225.5 |
| 3D | 256 条最近命中射线 | 30.5 | 46.6 |
| 3D | 每帧重新发射 32 个 240 m/s 的球 | 17.0 | 26.2 |

### 2D · Box2D 3.2.0

Butter（8 次速度迭代、1 子步）和 Box2D（1 个工作线程、4 个原生子步）均通过 12/12 项检查。200 个箱子组成 10 列相互独立的错位箱柱。允许自然休眠时，预热后 Butter 和 Box2D 分别累计 200 和 7,000 个活跃刚体步。Butter 的悬挂铰链也在预热期间停稳，详见[强制唤醒耗时与求解条件](docs/benchmarks/2026-12-21/README.md#2d-直接求解)。在独立的[配对测试](docs/benchmarks/2026-12-21/README.md#2d-单点接触与射线查询)中，Butter 的重复射线更快，Box2D 在网格射线和密集圆堆中更快。高速场景只撞墙一次，计时包括飞行和停稳。该项三轮数据波动大，24 轮配对复测中 Butter 为 635.65 µs，Box2D 为 390.50 µs，排名与主表相反。Box2D 改用单子步后通过 4/12 项检查，详见[补充数据](docs/benchmarks/2026-12-21/summary-single.csv)。

![12 个 2D 场景的 P95 耗时，对数刻度，两列数字分别为 Butter 和 Box2D](docs/benchmarks/2026-12-21/2d-p95.svg)

### 3D · Jolt 5.7.0

Butter 通过 8/8 项几何检查。高速球撞墙的最大位置误差为 0.50 mm，256 条射线全部命中预期刚体，距离误差为零。Jolt 通过 5/8 项。图中星号标出 `stack`、`mass_ratio` 和 `obstacles`，这三项的最大中心位移超过了 0.20 m 门槛。

![8 个 3D 场景的 P95 耗时，星号表示该引擎超过场景误差门槛](docs/benchmarks/2026-12-21/3d-p95.svg)

[复测报告与优化前后对照](docs/benchmarks/2026-12-21/README.md) · [本轮汇总 CSV](docs/benchmarks/2026-12-21/summary.csv) · [逐轮原始数据与构建指纹](docs/benchmarks/2026-12-21) · [测试与重绘命令](examples/README.zh-CN.md#复现实测与图表) · [历次 2D 验证](docs/optimization-20261016.md) · [3D 场景和误差定义](docs/bench-3d-jolt.md)

## 构建

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

## 测试

测试使用轻量断言，不依赖第三方测试框架。

| 测试 | 覆盖内容 |
| --- | --- |
| `test_math` | 向量、矩阵、四元数、AABB |
| `test_body` | Builder、质量、冲量、碰撞体 |
| `test_collision` | 球-球、球-盒、盒-盒、分离检测 |
| `test_world` | 重力、raycast、球落地稳定 |
| `test_features` | 接触点冲量、碰撞过滤、阻尼 |
| `test_position_solver` | 重力、接触投影、摩擦与堆叠 |
| `test_triggers` | trigger enter/exit、方向、销毁清理 |
| `test_shapes` | 胶囊、凸包、索引三角网格窄相位 |
| `test_broadphase` | 动态 AABB 树宽相、AABB 查询、大代理 |
| `test_2d` | 2D 刚体、碰撞、查询与约束 |
| `test_2d_ccd` | 薄墙、旋转/偏移扫掠、复合刚体位置修正、4–64 顶点多边形与失败隔离 |
| `test_2d_engine` | 显式 fixture、引擎接入与接触生命周期 |
| `test_3d_motion` | 位置轴冻结、角色移动、复合碰撞体过滤和材质、万级静态物体增量查询 |
| `test_3d_namespace` | 独立 3D 公共头文件 |
| `test_2d_stability` | 大规模落地、箱堆长期静置与关联唤醒/休眠 |
| `test_2d_tomcat_stack` | TomCat 原始箱体参数、实际时间推进与地板检查 |
| `test_2d_tomcat_circles` | TomCat 1,000 圆形回归（运行 `test_2d_tomcat_stack 1000 circles`） |
| `test_2d_optimization` | 宽相暴力对照、缓存失效、全休眠快速路径、运动学运动、求解器岛与顶点/CCD 缓冲 |
| `test_2d_mass` | 圆/盒/多边形质量、质心与转动惯量解析解、fixture 变换 |
| `test_2d_broadphase` | 动态树代理移动/删除、AABB 查询、射线投射与重算校验 |
| `test_2d_joints` | revolute 锚点、力臂、负载、motor 力矩上限、角度限位与 distance 回归 |
| `test_2d_capsule` | 胶囊作为精确几何：离散检测、射线查询、扫掠与 CCD 对同一形状一致 |
| `test_2d_contact_refresh` | 接触在第二次检测中持续维护，而不是整体重建 |
| `test_2d_obstacles` | 箱堆加数千静态障碍下的位置修正安全性 |
| `test_2d_substeps` | `Config::substeps` 买到的堆叠精度，以及关闭时零代价 |
| `test_2d_solver_options` | 位置松弛、关节交错求解与过修正保护 |
| `test_2d_lifetime` | 销毁刚体只影响它自己的接触、关节与槽位 |
| `test_2d_runtime` | 批量查询、稳定同步、CCD 包围盒与缓存/SIMD/并行路径对照 |
| `test_2d_mesh` | 网格索引开销、边界表面接触、接缝法线与双点流形 |
| `test_2d_adaptive`, `test_2d_callbacks_queries`, `test_2d_extra_joints`, `test_2d_chain_and_presets` | 自适应子步、回调与查询、扩展关节、链条和预设 |
| `test_3d_engine`, `test_3d_stability`, `test_3d_ccd`, `test_3d_mesh`, `test_3d_joints`, `test_3d_lifetime`, `test_3d_runtime`, `test_3d_solver`, `test_3d_geometry` | 引擎、稳定性、CCD、网格、关节、生命周期、运行时、求解器和几何 |

Release 一次通过 **42/42**。Debug 共通过 **42/42**，其中 Ninja 构建的两个求解器程序未能启动，改用 Visual Studio 生成器重建并单独通过。

## 3D 接口

使用 `butter::physics3d::World`。独立头 `<butter/physics3d/butter3d.h>` 和总头 `<butter/butter.h>` 提供同一套 3D 引擎，CMake 使用 `butter::physics3d`。旧版 `butter::World` 和碰撞体继承体系已删除。

通过 `body.transform.position` 和 `body.transform.rotation` 访问位姿，通过 `body.shape` 读取默认形状。复合刚体使用 `World::create_empty_body` 与 `World::add_fixture`。重力和固定步长通过 `World::Config` 配置。使用 `on_post_solve` 获取接触冲量，使用 `on_trigger` 监听重叠的进入与退出。宽相使用动态 AABB 树，三角网格自带局部 BVH。

```cpp
using namespace butter::physics3d;
World world(World::Config::game_default());
world.on_trigger = [](Body& a, Body& b, bool entering) { /* 处理进入或退出 */ };
world.create_body().static_body().sphere(3.0f).trigger().build();
```

### 位置约束与角色移动

`lock_translation(x, y, z)` 在世界坐标系中锁定质心的指定轴。示例中的滑块只能沿 X 轴平移，仍可旋转。刚体创建后可再次调用此方法，也可用 `set_position` 显式传送。带平移约束的接触岛使用标量求解。

```cpp
using namespace butter::physics3d;
World world(World::Config::game_default());
auto &slider = world.create_body().at(0, 2, 0).box(.5f, .5f, .5f)
                    .lock_translation(false, true, true).build();
slider.apply_impulse({1, 0, 0});

CharacterController player;
player.position = {3, 2, 0};
auto result = player.move(world, {0.05f, -0.02f, 0});
world.step(1.0f / 60);
```

`CharacterController` 是 Y 轴朝上的虚拟胶囊。以无穿透的胶囊中心为起点，每步传入位移，调用方负责重力、跳跃和速度积分。返回值包含实际位移、地面法线、接地、撞顶、侧碰和上台阶状态。可设置 `step_height`、`ground_snap` 和 `max_slope_radians`。扫描跳过触发器，可额外传入要忽略的刚体和查询过滤器。它尚不处理初始深度穿透、移动平台跟随或向动态刚体施加推力。

使用 `game_default()` 等关闭 `track_direct_field_writes` 的配置时，请通过 `set_position`、`set_shape` 等方法更新静态几何。宽相同步可只检查非静态刚体和修改记录中的静态刚体。默认配置保留直接字段写入检测。此优化仅涉及宽相同步，增删刚体等结构变化仍可能触发全量扫描。

3D 专项 CTest 覆盖稳定性、CCD、网格、关节、生命周期、运行时、几何和求解器。[Jolt 对标报告](docs/bench-3d-jolt.md) 提供复现步骤和各场景的数据。

## 2D 模块

2D API 位于 `butter::physics2d`，与 3D API 并列，不会改变现有 3D 代码：

```cpp
#include <butter/physics2d/butter2d.h>
using namespace butter::physics2d;

World world;
world.create_body().static_body().at(0, -1).box(20, 1).build();
auto& ball = world.create_body().dynamic().at(0, 5).circle(0.5f).build();
for (int i = 0; i < 120; ++i) world.step();
```

当前 2D 模块包含圆、盒、胶囊、凸多边形和索引三角网格窄相位、
动态 AABB 树宽相、PBD/冲量投影、摩擦、角运动、睡眠、碰撞过滤、
enter/exit trigger、raycast/AABB 查询、距离与 revolute 约束，以及
`physics2d_playground` 示例。`bench_2d [count] [circles|boxes] [awake] [staggered]`
检查落地正确性，分别报告活动与休眠阶段耗时；`awake` 显式保持刚体活动，以便对照，
`staggered` 让每个刚体从不同高度下落，从而真正走到「每个岛各自一条 CCD 时间线」。
圆、盒、胶囊和凸多边形已支持保守扫掠 CCD；网格仍为离散检测，因为保守推进需要闭式
支撑函数，而非凸三角形集合没有。网格自身带内部 BVH 加速（见下文网格段落）。

### 使用显式 fixture 接入引擎

`World::create_empty_body()` 创建没有 Builder 默认形状的动态刚体。
`add_fixture(body, definition)` 提供稳定且可独立移除的 fixture，支持局部变换、材质、trigger 和类别/掩码。
不要给 Builder 创建的单形状刚体再添加显式 fixture。

`contact_filter` 提供 fixture 级过滤；`on_contact(a, b, enter)` 报告显式 fixture 的实体接触与触发器状态转换。
休眠刚体保留接触；销毁 fixture 或刚体前会发送退出事件。回调期间 `locked() == true`，
世界结构修改应排队到回调或 `step()` 返回后。Builder 刚体继续使用 `on_trigger`；
Builder 与显式 fixture 的混合碰撞对参与求解，但不发布转换回调。

`destroy_fixture`、`destroy_joint`、`destroy_body` 分别释放对象，销毁刚体也会移除其关节。
`Body::user_data` 和 `Fixture::user_data` 为显式 64 位值。接入层可使用 `force`、`torque`、
`fixed_rotation` 和 `BodyType::Kinematic`；直接修改质量或类型时，必须同步质量和惯量的倒数。
显式复合刚体的 fixture 密度仅作为元数据，其质量与惯量由接入层提供。

距离关节支持旋转局部锚点与 `collide_connected`；软关节使用 `spring_stiffness` 和 `damping`。
铰链是真正的 revolute 约束：`add_hinge_joint(a, b, anchor_a, anchor_b)` 接收两个刚体各自的局部锚点，
`add_hinge_joint_at(a, b, world_point)` 则把两刚体钉在同一个世界坐标点上。铰链提供
`motor(speed, max_torque)` 与 `limit(lower, upper)`（或 `no_limit()`）；motor 与限位冲量都会
warm start，并在该功能被关闭时清零，因此关闭后的 motor 不会继续拉动刚体。
`Config::max_position_correction` 限制深穿透修正。射线查询检测圆与凸多边形的实际形状，
包含旋转盒子，并忽略起点位于内部的形状。

### 2D 宽相与求解器岛

2D world 使用动态 AABB 树而非均匀网格。代理带有一个宽松（fat）AABB，只有移动超出
margin 才会重新插入；同一棵树同时支撑射线投射与 AABB 查询。`Config::broadphase_fat_margin`
可覆盖该 margin（取负值则沿用由 CCD 容差推导的自动值），`world.broadphase_candidate_count()`
返回上一次宽相输出的候选对数量。

随后接触与关节会按「唤醒中的动态刚体」划分为求解器岛（solver island）。共享的静态地板
刻意不会把两堆箱子合并，因此互不相邻的箱堆保持为独立的岛，而没有任何唤醒刚体的岛会被
直接跳过。由于两个岛不共享任何刚体，依次求解它们与做一次全局 Gauss-Seidel 扫描等价，
所以岛划分是纯粹的性能改动。`world.step_statistics().solver_islands` 给出上一步的岛数量。

### 2D 网格加速与表面

2D `Mesh` 自带一层覆盖其三角形的 BVH，由三角形构建，顶点变化时失效。查询沿索引下降而不是
遍历每个三角形，因此三角形数量不再出现在每步开销里：80 个三角形每步 22.24 次三角形测试，
3200 个三角形每步 24.03 次——三角形数量 40 倍，开销 1.08 倍。网格的世界包围盒直接从索引读出，
不再每次由所有三角形重新推导；`mesh_triangle_tests()` 返回累计计数，使这条性质可以被断言而不是假设。

网格的**表面**是它的边界。相邻三角形之间的切缝位于材质内部，永远不应产生接触，因此陷入地形
内部的刚体是从最近的地表边被弹出，而不是被某个切缝弹出。该边带有自己的朝外法线：对已经越过
该边的刚体而言，「从边指向刚体中心」的方向指向内侧，若照此处理只会把刚体更深地推入地板。
网格接触也会得到真正的双接触点流形，因此放在网格地板上的盒子由它所接触的整条面支撑，
而不是退化为单点。

接缝不是特征。盒子滑过一百个三角形的网格地板要跨过九十九条接缝，最终位置与滑过单个四边形
完全一致（两者都是 `x=8.06117, y=0.5`），因为共线的边界边在构建接触前已合并。

### 2D 连续碰撞检测（CCD）

默认对动态刚体与静态/运动学刚体启用 CCD。设置 `body.bullet = true`（或 Builder 的 `.bullet()`）后，
只要动态碰撞对任一方为 bullet，也会进行连续检测。`config.ccd.enabled = false` 恢复离散推进；3D 求解器不受影响。

CCD 使用扫掠包围盒与分离平面的保守推进，支持圆、盒、胶囊和凸多边形，
计入双方平移、未折返的角度变化及旋转 fixture 偏移。
推进到最早接触时刻后求解弹性与摩擦冲量，再检测剩余运动；力与阻尼每个外层物理步只积分一次。
fixture 掩码、自定义过滤与关节禁碰设置均生效。显式 fixture 会为 CCD 撞击发送状态转换事件，
同一步内反弹离开的接触可产生一对进入/退出事件。

`config.ccd.max_impacts` 默认 32，按**运动刚体**限制撞击次数；`max_iterations` 默认 64，
`tolerance` 默认 0.0001 世界单位。同一时刻的接触成批求解；次数耗尽、未收敛或零时间重复命中时，
只保守钳制参与物体的剩余运动，其他物体继续经过 CCD 推进。
`world.ccd_statistics()` 分别记录上述失败原因、刚体/碰撞体索引、已推进时间和局部剩余时间。
`remaining_time` 表示最大的局部钳制区间，不是整个世界丢弃的时间；局部钳制仍是保守降级，不能视为等质量运动。

持续接触使用裁剪生成的多边形双接触点、特征/锚点匹配、累计法向与摩擦冲量和热启动。
速度求解与位置修正分开；接触和关节的位置修正也会检测静态及运动学障碍，包括原候选列表外的薄墙。
接触/关节相连的动态刚体整体唤醒与休眠，共用静态地板不会把无关物体并成一组。

网格仍采用离散检测：保守推进需要闭式支撑函数，非凸三角面集合没有。传感器仅检测步末重叠，
不阻止 CCD 运动。直接设置位置的瞬移不做扫掠，初始穿透需要离散恢复。
多边形必须凸且非退化，角度应保持连续（整圈是 `2*pi`，不是零）。
位置修正保护覆盖与 CCD 相同的凸形状。

CCD 按「扫掠岛」调度，而不是整场景一起调度。运动物体先按「一方能否真的通过冲量改变
另一方路径」划分：只有两个动态刚体中至少一个是 bullet 时才会互相检测，而运动学刚体是
给定运动、不吸收冲量，因此它撞开的物体不会反过来改变平台自己的走向。于是孤立的 bullet
或运动平台不再把所有无关运动物体绑到同一条时间线上。每个岛在一次调用内推进到自己的
步末，静态索引因此只建一次而不是每岛重建。bullet 与运动学刚体仍然与它们真正能触达的一切耦合，划分只是不再耦合它们
触达不到的部分。

原始 fixture 箱堆复现与独立静态环境时间线见 [TomCat 零时间 CCD 修复记录](docs/ccd-zero-time-followup.md)。
首次错误诊断、压力测试命令、计时边界和限制见 [2D 正确性与验证](docs/physics2d-correctness.md)。
历史耗时倍数不作为优化目标；先验证实际时间推进、穿透、休眠和活动状态是否可比。

`test_2d_ccd` 覆盖关闭 CCD 的穿透负对照、薄墙圆/盒/多边形撞击、运动学物体、bullet 对、
旋转与偏移扫掠、多次反弹、过滤、休眠、接触转换、预算回退和确定性的密集时间采样参照。
Release 构建保留这些检查。

## 示例

```bash
cmake -S . -B build -DBUTTER_BUILD_EXAMPLES=ON
cmake --build build
./build/examples/hello_butter
./build/examples/falling_boxes
./build/examples/chain
./build/examples/playground
```

基于 GLFW 的爆炸炸碎箱子堆示例有独立文档：
[examples/README.zh-CN.md](examples/README.zh-CN.md)。

```bash
cmake -S . -B build -DBUTTER_GLFW_DIR=E:/Github/glfw
cmake --build build --target exploding_crates
./build/examples/exploding_crates
```

Windows 下若 `E:/Github/glfw` 存在，CMake 会自动检测；否则显式传入
`-DBUTTER_GLFW_DIR=<你的 GLFW 源码路径>`。GLFW 仅作为外部依赖链接，不复制进 Butter。

## 路线图

### 已完成

- C++20 header-only 核心库
- 数学库、刚体、Builder、世界、事件系统
- 球、盒、胶囊碰撞；盒-盒 SAT
- 冲量求解、摩擦、位置修正
- 接触点角速度计算，翻滚物体会被摩擦减速
- 碰撞过滤、线性/角阻尼、睡眠
- 动态 AABB 树宽相、trigger enter/exit 状态
- 胶囊、凸包（GJK/EPA）和索引三角网格窄相位碰撞
- 爆炸 + 动态破碎示例
- 2D 凸形状 CCD、持续接触流形、热启动与关联休眠
- TomCat 原始圆/箱体回归及区分活动状态的计时诊断
- 速度几何预计算、小型 CCD 顶点缓冲与全休眠快速路径
- 包含复合 fixture 偏移的位置修正保守预筛选
- 形状/fixture/密度变化时解析重算 2D 质量、质心与转动惯量
- 缓存旋转的接触几何、SoA 接触点存储与开放寻址扁平接触缓存
- 2D 均匀网格换成动态 AABB 树，同一棵树支撑射线投射与 AABB 查询
- 2D 铰链升级为真正的 revolute 约束，支持 motor、角度限位与热启动冲量
- 基于唤醒动态刚体的求解器岛、按需构建 CCD 几何，并对齐 Box2D 求解顺序
- 形状/材质/过滤各自带版本号与脏登记，每个刚体的派生数据每步只重算一次
- 持续维护接触：几何刷新后接触继续存在，只更新其求解参数
- 静态/运动学障碍索引，位置修正只检测邻近候选
- 在 `bench_2d_solver_quality` 中系统比较求解安排（子步 vs 迭代、位置松弛、`interleave_joints`）
- 2D 胶囊纳入 CCD 扫掠；网格内部 BVH、边界表面接触、接缝法线合并与真正的双点流形
- CCD 按扫掠岛调度，孤立的 bullet 或运动平台不再把无关运动物体绑到同一条时间线
- 带代数的刚体句柄与销毁时的局部接触/约束清理，以及可复用槽位

### 近期

- 扩展 2D 网格 CCD 覆盖
- 堆叠稳定性和接触求解质量提升
- 在匹配活动状态的基准下减少密集接触检测和缓存开销
- 优化串行流程时保持薄墙 CCD 与长期静置稳定性
- 扩展极端质量比下的关节稳定性测试

### 中期

- 提升并行求解器的扩展性
- 简单软体、布料、弹簧骨骼
- 车辆与角色控制器

### 远期

- 流体与粒子
- 软体 FEM
- 可视化调试器与编辑器

## 文档与 V1.0 模块导航

- [快速入门](docs/quickstart/README.md) · [架构总览](docs/architecture/README.md) · [Butter 2D 指南](docs/physics2d/README.md) · [Butter 3D 指南](docs/physics3d/README.md)
- [角色控制器](docs/character/README.md) · [碰撞过滤与材质](docs/collision/README.md) · [约束与可破坏关节](docs/constraints/README.md) · [空间查询](docs/queries/README.md)
- [性能与内存](docs/performance/README.md) · [多线程流水线](docs/multithreading/README.md) · [快照与确定性](docs/determinism/README.md) · [高级物理扩展（浮力/绳索/布娃娃/车辆）](docs/extensions/README.md)
- [引擎集成（C++/C ABI/C#/TomCat）](docs/integration/README.md) · [迁移指南（Box2D/Jolt/Unity）](docs/migration/README.md) · [示例说明](examples/README.zh-CN.md)

## 许可证

本项目使用 [MIT License](LICENSE)。
