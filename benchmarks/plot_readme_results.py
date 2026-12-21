"""Render the README figures and summary from one directory of comparison CSVs."""

import argparse
import csv
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def collect(folder, dimension, suffix=""):
    groups = {}
    if dimension == "2D":
        paths = [folder / f"2d-{name}{suffix}.csv" for name in ("all", "extended")]
        count = 12
    else:
        paths = [folder / f"3d-{i}.csv" for i in (1, 2, 3)]
        count = 8
    for run, path in enumerate(paths):
        for row in read_rows(path):
            if dimension == "2D":
                scene, sample = row["scenario"], int(row["round"])
                time, passed = 1000 * float(row["p95_ms"]), row["quality_pass"] == "1"
            else:
                scene, sample = row["scene"], run
                time, passed = float(row["p95_us"]), row["result"] == "PASS"
            trials = groups.setdefault((scene, row["engine"]), {})
            if sample in trials:
                raise ValueError(f"Duplicate sample for {scene} in {path}")
            trials[sample] = (time, passed)

    scenes = list(dict.fromkeys(scene for scene, _ in groups))
    if len(scenes) != count or len(groups) != count * 2:
        raise ValueError(f"Incomplete {dimension} comparison")
    refs = {engine for _, engine in groups if engine != "Butter"}
    if len(refs) != 1:
        raise ValueError(f"Mixed references: {refs}")
    ref = refs.pop()
    legacy_jolt = dimension == "3D" and ref == "Jolt"
    if not legacy_jolt and not ref.startswith("Box2D-" if dimension == "2D" else "Jolt-"):
        raise ValueError(f"Unexpected reference: {ref}")
    summary = []
    for scene in scenes:
        for engine in ("Butter", ref):
            trials = groups[scene, engine]
            if set(trials) != {0, 1, 2}:
                raise ValueError(f"Expected three samples for {scene}, {engine}")
            times, gates = zip(*trials.values())
            summary.append((dimension, scene, engine, median(times), all(gates)))
    return summary


def draw(folder, rows):
    dimension = rows[0][0]
    reference = "Jolt 5.0.0" if rows[1][2] == "Jolt" else rows[1][2].replace("-", " ")
    scenes = [row[1] for row in rows[::2]]
    fig, ax = plt.subplots(figsize=(9, 1.8 + .38 * len(scenes)))
    fig.subplots_adjust(left=.16, right=.71, top=.83, bottom=.16)
    fig.text(.045, .94, f"{dimension}  /  Butter vs {reference}", weight="bold", fontsize=17)
    fig.text(.045, .885, "Median of three P95 values   ·   Lower is faster", fontsize=11)
    colors = ("#146959", "#86451c")
    for col, label in enumerate(("Butter", reference)):
        ax.text(1.21 + col * .27, 1.025, label, transform=ax.transAxes, ha="right",
                color=colors[col], weight="bold", fontsize=10)
    for i, scene in enumerate(scenes):
        pair = rows[2*i:2*i+2]
        ax.axhline(i, color="#e8eced", lw=.7, zorder=0)
        ax.plot([row[3] for row in pair], [i, i], color="#89989e", lw=1.3)
        for col, (_, _, _, time, passed) in enumerate(pair):
            ax.scatter(time, i, marker=("o", "s")[col] if passed else "X",
                       color=colors[col], s=57, edgecolor="white", linewidth=.7, zorder=3)
            ax.text(1.21 + col * .27, i, f"{time:,.1f}" + ("" if passed else " *"),
                    transform=ax.get_yaxis_transform(), ha="right", va="center",
                    fontsize=10, color=colors[col])
    ax.set_yticks(range(len(scenes)), labels=scenes)
    ax.set_ylim(len(scenes) - .55, -.55)
    if dimension == "2D":
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    else:
        ax.set_xlim(left=0)
        ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.set_xlabel("P95 time (µs)" + ("  ·  log scale" if dimension == "2D" else ""))
    ax.tick_params(axis="both", which="both", length=0, pad=6)
    ax.spines[:].set_visible(False)
    if any(not row[4] for row in rows):
        fig.text(.045, .012, "× / *  Exceeded the scene’s geometric error limit.", fontsize=9)
    fig.savefig(folder / f"{dimension.lower()}-p95.svg", metadata={"Date": None})
    plt.close(fig)


def write_summary(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("dimension", "scene", "engine", "median_p95_us", "all_gates_pass"))
        for dimension, scene, engine, time, passed in rows:
            writer.writerow((dimension, scene, engine, f"{time:.1f}", int(passed)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    plt.rcParams.update({"svg.hashsalt": "butter-benchmarks", "svg.fonttype": "none",
                         "text.color": "#23333b", "axes.labelcolor": "#23333b"})
    rows = []
    for dimension in ("2D", "3D"):
        results = collect(folder, dimension)
        draw(folder, results)
        rows.extend(results)
    write_summary(folder / "summary.csv", rows)
    if (folder / "2d-all-single.csv").exists():
        write_summary(folder / "summary-single.csv", collect(folder, "2D", "-single"))


if __name__ == "__main__":
    main()
