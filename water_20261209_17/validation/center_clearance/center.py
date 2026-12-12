"""Check the change in clearance at the midpoint of the visible front edge."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from minimum_clearance import compare as mc
from matplotlib import pyplot as plt
from lower_edge import FRACTION, XS


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def draw(profiles, delta, dx, center, manual):
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(11.6, 4.5),
                                   gridspec_kw={"width_ratios": [1.32, 1]}, layout="constrained")
    fig.suptitle("Foam board   /   Clearance above the base", x=0.068, ha="left",
                 fontsize=16, fontweight="bold", color="#163047")
    ax.axvline(50, color="#8c9ca8", lw=1, ls="--")
    for name, curve, color in zip(("Unloaded", "Loaded"), profiles, ("#21699a", "#b94c23")):
        ax.plot(100 * FRACTION, curve, color=color, lw=1.6, label=name)
        ax.scatter(50, curve[center], color=color, s=35, zorder=5)
        ax.annotate(f"{curve[center]:.2f} mm", (50, curve[center]), xytext=(0, 16),
                    textcoords="offset points", ha="center", color=color, fontweight="bold")
        j = curve.argmin()
        ax.scatter(100 * FRACTION[j], curve[j], facecolor="white", edgecolor=color, s=32, zorder=4)
        ax.annotate(f"min at {100 * FRACTION[j]:.1f}%", (100 * FRACTION[j], curve[j]),
                    xytext=(0, -17), textcoords="offset points", ha="center", color=color, fontsize=9)
    ax.set(xlabel="Position along visible front edge (%)", ylabel="Clearance (mm)",
           xticks=[0, 25, 50, 75, 100], xlim=(0, 100),
           ylim=(profiles.min() - 1.1, profiles.max() + .55))
    ax.set_title("Same position before and after loading", loc="left", pad=10, fontsize=12)
    ax.legend(frameon=False, loc="upper right", ncol=2)
    mask = abs(dx) <= 5
    zoom.plot(dx[mask], delta[mask], color="#007771", lw=1.8, marker=".", ms=5)
    zoom.scatter(0, delta[center], color="#007771", s=42, zorder=4)
    zoom.annotate(f"Photo at center   {delta[center]:.3f} mm", (0, delta[center]),
                  xytext=(0, 15), textcoords="offset points", ha="center",
                  color="#006862", weight="bold")
    zoom.axhline(manual, color="#485466", ls="--")
    zoom.text(-4.9, manual - .012, f"Manual   {manual:.2f} mm", color="#36455a", weight="bold")
    zoom.set_title("Sensitivity to position along the edge", loc="left", pad=10, fontsize=12)
    zoom.set(xlabel="Offset from midpoint (mm)", ylabel="Clearance decrease (mm)",
             xlim=(-5.2, 5.2), ylim=(min(manual, delta[mask].min()) - .023,
                                    max(manual, delta[mask].max()) + .023))
    for panel in (ax, zoom):
        panel.spines[["top", "right"]].set_visible(False)
        panel.spines[["left", "bottom"]].set_color("#a3b2bd")
        panel.grid(axis="y", color="#e0e7eb", lw=.8)
        panel.set_axisbelow(True)
    fig.savefig(HERE / "center_clearance.png", dpi=175, facecolor="white")
    plt.close(fig)


def main():
    hand = read(HERE / "measurements.json")
    grid = read(mc.WATER / "rectified/grid.json")
    plane = read(mc.HERE / "reference_base_plane.json")
    old = read(mc.HERE / "comparison.json")
    tag = hand["tag_outer_edge_mm"]
    if not np.allclose([grid["tag_edge_mm"], old["tag_edge_mm"]], tag):
        raise ValueError("Check the measured tag scale before comparing the two analyses")
    contours = mc.front_contours(grid, 1.0)
    offset = plane["offset_mm"] * tag / plane["source_tag_edge_mm"]
    gaps, _, _ = mc.clearance_summary(contours, np.array(plane["unit_down_normal_xyz"]), offset)
    states = ("unloaded", "loaded")
    profiles = np.array([gaps[s] for s in states])
    # Both analyses use the same contours and base plane. Only the sampling position changes.
    np.testing.assert_allclose(profiles.min(axis=1),
                               [old["image"][s]["minimum_clearance_mm"] for s in states], atol=1e-4)
    i = np.flatnonzero(FRACTION == .5).item()
    dx = (XS - XS[i]) * grid["mm_per_pixel"]
    delta = profiles[0] - profiles[1]
    measured = hand["unloaded_mm"] - hand["loaded_mm"]
    check = old["native_image_repeat"]["base_plane_in_measured_frame"]
    repeat = (contours["loaded"][i] - contours["unloaded"][i]) @ check["unit_down_normal_xyz"]
    out = {
        "tag_edge_mm": tag, "position_percent": 100 * FRACTION[i],
        "image_mm": {s: gaps[s][i] for s in states},
        "image_minus_manual_mm": {s: gaps[s][i] - hand[s + "_mm"] for s in states},
        "manual_decrease_mm": round(measured, 2), "image_decrease_mm": delta[i],
        "image_minus_manual_decrease_mm": delta[i] - measured,
        "difference_relative_to_manual_pct": 100 * (delta[i] - measured) / measured,
        "alternate_base_plane_decrease_mm": repeat,
        "same_position_decrease_range_mm": {},
    }
    for radius in (1, 2, 5):
        values = delta[abs(dx) <= radius]
        out["same_position_decrease_range_mm"][f"within_{radius}_mm"] = [values.min(), values.max()]
    (HERE / "comparison.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    draw(profiles, delta, dx, i, measured)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
