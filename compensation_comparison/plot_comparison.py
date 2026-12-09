"""Rebuild the three-load DIC comparison from the published pose controls."""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator


HERE = Path(__file__).resolve().parent
REPO = HERE.parent
VIEWS = ("front", "left", "right")
VIEW_TITLES = ("Front", "Left oblique", "Right oblique")
METRICS = ("bend_mm", "top_strain_pct", "bottom_strain_pct")
TITLES = ("Central deflection", "Upper-layer axial strain", "Lower-layer axial strain")
ON, OFF = "#196379", "#b2522d"
INK, MUTED = "#1f3038", "#52616b"

# Column triplets give pose on, pose fixed, and the published difference.
SOURCES = {
    "metal": ("water_analysis/motion_control/metal_only_comparison.csv", (
        ("center_bend_compensated_mm", "center_bend_uncompensated_mm", "center_bend_delta_mm"),
        ("center_eps_top_compensated_pct", "center_eps_top_uncompensated_pct", "center_eps_top_delta_pp"),
        ("center_eps_bottom_compensated_pct", "center_eps_bottom_uncompensated_pct", "center_eps_bottom_delta_pp"),
    )),
    "metal_bottle": ("water_analysis/motion_control/water_comparison.csv", (
        ("compensated_bend_mm", "fixed_pose_bend_mm", "fixed_minus_compensated_bend_mm"),
        ("compensated_eps_top_pct", "fixed_pose_eps_top_pct", "fixed_minus_compensated_eps_top_pp"),
        ("compensated_eps_bottom_pct", "fixed_pose_eps_bottom_pct", "fixed_minus_compensated_eps_bottom_pp"),
    )),
    "large_metal_bottle": ("bigblock_analysis/motion_control/comparison.csv", (
        ("pose_on_bend_mm", "pose_fixed_bend_mm", "fixed_minus_on_bend_mm"),
        ("pose_on_top_eps_pct", "pose_fixed_top_eps_pct", "fixed_minus_on_top_eps_pp"),
        ("pose_on_bottom_eps_pct", "pose_fixed_bottom_eps_pct", "fixed_minus_on_bottom_eps_pp"),
    )),
}


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def difference_column(metric):
    return "off_minus_on_" + metric.replace("_pct", "_pp")


def collect():
    measured = read_csv(REPO / "bigblock_analysis/three_loads.csv")
    loads = {(r["condition"], r["view"]): r for r in measured}
    results = []
    for condition, (path, columns) in SOURCES.items():
        pairs = read_csv(REPO / path)
        if sorted(r["view"] for r in pairs) != sorted(VIEWS):
            raise ValueError(f"{path}: expected one paired result per view")
        for pair in pairs:
            view = pair["view"]
            ref = loads[condition, view]
            row = dict(condition=condition, view=view, mass_g=int(float(ref["total_g"])),
                       load_N=float(ref["weight_N"]))
            for metric, fields, source_on in zip(METRICS, columns, (
                    "center_bend_mm", "eps_top_percent", "eps_bottom_percent")):
                on, off, delta = (float(pair[field]) for field in fields)
                if not (math.isclose(on, float(ref[source_on]), abs_tol=1e-10) and
                        math.isclose(off - on, delta, abs_tol=1e-10)):
                    raise ValueError(f"Inconsistent paired values for {condition}/{view}/{metric}")
                row["on_" + metric] = on
                row["off_" + metric] = off
                row[difference_column(metric)] = delta
            results.append(row)
    return sorted(results, key=lambda row: (row["load_N"], VIEWS.index(row["view"])))


def paired_figure(rows):
    fig, axes = plt.subplots(3, 3, figsize=(11, 8.15), sharex=True, sharey="row")
    fig.subplots_adjust(left=.099, right=.985, bottom=.105, top=.818, hspace=.31, wspace=.10)
    fig.text(.067, .961, "Camera-motion compensation across three loads",
             fontsize=21, weight="bold", color=INK)
    fig.text(.068, .923, "Foam-board DIC   /   central 45–55% of the visible side face",
             fontsize=11, color=MUTED)
    fig.legend(handles=[Patch(facecolor=ON, label="On  ·  pose estimated per frame"),
                        Patch(facecolor="#f5e1d6", edgecolor=OFF, hatch="///",
                              label="Off  ·  first unloaded pose held fixed")],
               loc="center left", bbox_to_anchor=(.062, .878), ncol=2, frameon=False,
               columnspacing=2.1, handlelength=1.6)
    x = np.arange(3)
    width = .30
    labels = ("Central deflection (mm)", "Upper-layer strain (%)", "Lower-layer strain (%)")
    ticks = ((0, 2, 4, 6), (-1, 0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
    for col, view in enumerate(VIEWS):
        readings = [r for r in rows if r["view"] == view]
        for i, metric in enumerate(METRICS):
            ax = axes[i, col]
            on = [r["on_" + metric] for r in readings]
            off = [r["off_" + metric] for r in readings]
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#dce2e5", linewidth=.7)
            ax.bar(x - width / 2, on, width, color=ON, zorder=3)
            ax.bar(x + width / 2, off, width, facecolor="#f5e1d6",
                   edgecolor=OFF, hatch="///", linewidth=1.05, zorder=3)
            ax.axhline(0, color="#5d6b73", linewidth=.9)
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=4)
            ax.yaxis.set_major_locator(FixedLocator(ticks[i]))
            ax.set_xticks(x, [f"{r['load_N']:.2f}" for r in readings])
            if i == 0:
                ax.set_title(VIEW_TITLES[col], pad=10, fontsize=12.5, weight="bold")
            if col == 0:
                ax.set_ylabel(labels[i], labelpad=7)
            if i in (1, 2) and view == "right":
                ax.annotate(f"{off[0]:+.2f}%", (width / 2, off[0]),
                            xytext=(0, 4), textcoords="offset points", ha="center",
                            va="bottom", color=OFF, fontsize=9, weight="bold")
        axes[-1, col].set_xlabel("Applied load (N)", labelpad=7)
    for i, metric in enumerate(METRICS):
        values = [r[state + metric] for r in rows for state in ("on_", "off_")]
        high, low = max(values), min(0, min(values))
        span = high - low
        axes[i, 0].set_ylim(0 if i == 0 else low - .08 * span, high + .17 * span)
    fig.text(.068, .021, "Deflection is downward relative to the two end bands. "
             "Positive axial strain indicates tension.", fontsize=9, color=MUTED)
    fig.savefig(HERE / "compensation_by_view.png", dpi=210, facecolor="white")
    plt.close(fig)


def difference_figure(rows):
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.25))
    fig.subplots_adjust(left=.108, right=.987, bottom=.218, top=.725, wspace=.13)
    fig.text(.056, .915, "Effect of switching compensation off",
             fontsize=21, weight="bold", color=INK)
    fig.text(.057, .833, "Each cell shows the fixed-pose result minus the per-frame result.",
             fontsize=11, color=MUTED)
    cmap = LinearSegmentedColormap.from_list("signed_effect", [ON, "#f7f8f6", OFF])
    strain_limit = max(abs(r[difference_column(m)]) for r in rows for m in METRICS[1:])
    for col, metric in enumerate(METRICS):
        ax = axes[col]
        data = np.array([[r[difference_column(metric)] for r in rows if r["view"] == view]
                         for view in VIEWS])
        limit = np.abs(data).max() if col == 0 else strain_limit
        ax.imshow(data, vmin=-limit, vmax=limit, cmap=cmap, aspect="auto")
        for (i, j), val in np.ndenumerate(data):
            precision = 4 if col == 0 else 3
            ax.text(j, i, f"{val:+.{precision}f}", ha="center", va="center",
                    fontsize=11, weight="medium", color="white" if abs(val) > .71 * limit else INK)
        ax.set_title(TITLES[col] + (" (mm)" if col == 0 else " (pp)"),
                     fontsize=11, pad=11, weight="bold")
        ax.set_xticks(range(3), [f"{r['load_N']:.2f}" for r in rows if r["view"] == "front"])
        ax.set_yticks(range(3), VIEW_TITLES if col == 0 else [""] * 3)
        ax.set_xlabel("Applied load (N)", labelpad=6)
        ax.set_xticks(np.arange(-.5, 3, 1), minor=True)
        ax.set_yticks(np.arange(-.5, 3, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="both", length=0, pad=5)
        ax.spines[:].set_visible(False)
    fig.text(.057, .055, "Teal = decrease   /   rust = increase.   Strain differences are in "
             "percentage points (pp). Colour scales are separate for mm and pp.",
             color=MUTED, fontsize=9)
    fig.savefig(HERE / "compensation_differences.png", dpi=210, facecolor="white")
    plt.close(fig)


def main():
    rows = collect()
    with (HERE / "three_load_compensation.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "axes.labelcolor": INK, "axes.titlecolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    paired_figure(rows)
    difference_figure(rows)


if __name__ == "__main__":
    main()
