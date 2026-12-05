# Butter 示例与诊断

[English](README.md)

从仓库根目录运行以下命令。2D 示例使用 `butter::physics2d`，3D 示例使用 `butter::physics3d`。

| 目标 | 用途 | 额外依赖 |
| --- | --- | --- |
| `hello_butter` | 最小 3D 模拟 | 无 |
| `falling_boxes` | 3D 刚体落地 | 无 |
| `chain` | 3D 关节链 | 无 |
| `playground` | 3D 控制台示例 | 无 |
| `physics2d_playground` | 控制台 2D 箱体模拟 | 无 |
| `exploding_crates` | 交互式 3D 爆炸与破碎 | GLFW 和 OpenGL |

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_EXAMPLES=ON
cmake --build build --config Release
```

单配置生成器运行 `./build/examples/physics2d_playground`；
Visual Studio 运行 `./build/examples/Release/physics2d_playground.exe`。
`physics2d_playground` 是控制台示例，不含交互渲染窗口。

## 爆炸炸碎箱子堆

一个使用 Butter 3D 物理引擎和 GLFW 渲染的示例。

## 展示内容

- 箱子从空中受重力掉落。
- 通过真实物理碰撞、翻滚，逐渐稳定成堆。
- 初始三秒用于让箱堆在重力下落地并稳定；之后会自动引爆，也可以提前按 `空格`。
- 受到的爆炸冲量超过阈值的箱子会破碎成更小的碎片。
- 碎片和未破碎的箱子沿不同轨迹飞散，随后减速并停下。

## 构建

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_EXAMPLES=ON -DBUTTER_GLFW_DIR=E:/Github/glfw
cmake --build build --config Release --target exploding_crates
```

## 运行

```bash
./build/examples/exploding_crates
```

Windows 下运行：

```bash
build/examples/Release/exploding_crates.exe
```

## 操作

| 输入 | 功能 |
| --- | --- |
| `空格` | 引爆 |
| `P` | 暂停 / 继续 |
| `R` | 重置场景 |
| 鼠标拖动 | 旋转视角 |
| 鼠标滚轮 | 缩放 |
| `左` / `右` | 减速 / 加速模拟 |
| `Esc` | 退出 |

## 物理细节

- 持续爆炸力场在若干帧内持续推动物体。
- 偏离质心的冲量让箱子翻滚旋转。
- 接触点相对速度包含角速度，因此旋转的碎片会被摩擦减速。
- 线性和角阻尼让碎片失去能量并最终稳定。

## 复现实测与图表

本轮数据来自独立的无渲染基准。每行是三轮 P95 的中位数，查询以整批射线为单位。2026-12-05 构建使用 Butter `f0c1469`，两次全量 CTest 均通过（Debug **41/41**，Release **41/41**）。

| 场景 | Butter P95 (µs) | 对照 P95 (µs) |
|---|---:|---:|
| 2D · 200 个盒子堆叠 | 894.8 | 235.7 (Box2D-2.4.1) |
| 2D · 网格中 100 条射线 | 73.6 | 48.2 (Box2D-2.4.1) |
| 3D · 256 条最近命中射线 | 31.9 | 49.7 (Jolt) |
| 3D · 32 个高速球撞墙 | 20.1 | 45.0 (Jolt) |

[查看全部 20 个场景的图表](../README.zh-CN.md#2d-与-3d-基准) · [原始 CSV 与构建指纹](../docs/benchmarks/2026-12-05)

2D 的 `all` 和 `extended` 分别覆盖 8 和 4 个场景。每个引擎每场景测三轮，每轮预热 60 步（`sleep_stack` 为 300 步），计时 300 步。两者均使用自然休眠、8 次速度迭代和 1 个子步。3D 每次启动按 Butter、Jolt、Jolt、Butter 的顺序运行，每个引擎合并两组样本计算 P95，每组预热 15 步、计时 180 步。重复启动三次。图中保留超过几何门槛的行，3D 程序会在输出完整 CSV 后返回 1。

以下为 Windows PowerShell / Visual Studio 命令。绘图使用 Python 和 Matplotlib。离线构建可分别传入 `BUTTER_BOX2D_SOURCE_DIR` 和 `BUTTER_JOLT_SOURCE_DIR`。单配置生成器的程序路径省略 `Release/`。

~~~powershell
cmake -S . -B build/readme-2d -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_BENCHMARKS=ON -DBUTTER_COMPARE_BOX2D=ON
cmake -S . -B build/readme-3d -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_BENCHMARKS=ON -DBUTTER_COMPARE_JOLT=ON
cmake --build build/readme-2d --config Release --target bench_2d_compare
cmake --build build/readme-3d --config Release --target bench_3d_compare

$out = New-Item -Force -ItemType Directory build/readme-results
$proc = Get-Process -Id $PID
$previous = $proc.ProcessorAffinity
try {
    $proc.ProcessorAffinity = [IntPtr]4
    foreach ($set in 'all','extended') {
        & ./build/readme-2d/benchmarks/Release/bench_2d_compare.exe $set 300 1000 8 1 natural optimized 2> "$out/2d-$set.metadata.txt" | Set-Content -Encoding ascii "$out/2d-$set.csv"
        if ($LASTEXITCODE -ne 0) { throw "Incomplete 2D run" }
    }
    foreach ($i in 1..3) {
        & ./build/readme-3d/benchmarks/Release/bench_3d_compare.exe 2> "$out/3d-$i.metadata.txt" | Set-Content -Encoding ascii "$out/3d-$i.csv"
        $code = $LASTEXITCODE
        $rows = Import-Csv "$out/3d-$i.csv"
        if ($rows.Count -ne 16 -or $code -ne [int]($rows.result -contains 'FAIL')) { throw "Incomplete 3D run" }
    }
} finally {
    $proc.ProcessorAffinity = $previous
}
python benchmarks/plot_readme_results.py build/readme-results
~~~

仅用已发布的 CSV 重绘两张图并生成汇总表：

~~~sh
python benchmarks/plot_readme_results.py docs/benchmarks/2026-12-05
~~~

## 2D 回归与基准

显式开启测试和内部基准：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUTTER_BUILD_TESTS=ON -DBUTTER_BUILD_BENCHMARKS=ON
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Visual Studio / Windows 命令：

```powershell
.\build\tests\Release\test_2d_ccd.exe
.\build\tests\Release\test_2d_tomcat_stack.exe 1000 circles 360
.\build\tests\Release\test_2d_tomcat_stack.exe 500 boxes 3600
.\build\tests\Release\test_2d_tomcat_stack.exe 1000 boxes 3600
.\build\benchmarks\Release\bench_2d.exe 1000 circles
.\build\benchmarks\Release\bench_2d.exe 1000 boxes
.\build\benchmarks\Release\bench_2d.exe 1000 boxes awake
```

单配置构建去掉路径中的 `Release/` 和 `.exe`。箱堆程序参数依次是刚体数、
`circles`/`boxes` 和总步数（包括前 60 个预热步）。3,600 步用于观察 60 秒，
检查地面几何边界、时间推进和 CCD 异常。薄墙测试还覆盖旋转、复合偏移以及 4／16／17／64 顶点多边形。

`bench_2d` 可分别统计活动和休眠阶段的耗时、活动刚体步数与分配量。`awake` 在每步主动唤醒刚体，可用于诊断休眠对结果的影响。

返回主 README：[../README.zh-CN.md](../README.zh-CN.md)。
