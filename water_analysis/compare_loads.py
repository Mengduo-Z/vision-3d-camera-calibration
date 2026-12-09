"""Compare the two experiments at equal relative positions on the foam side."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
VIEWS = ("front", "left", "right")


def measurements(path, comparison):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return [r for r in csv.DictReader(src) if r["comparison"] == comparison]


def by_view(rows):
    return {r["view"]: r for r in rows}


def compare_motion(water, primary):
    dest = ROOT / "motion_control"
    fixed = by_view(measurements(dest / "fixed_pose_summary.csv", primary))
    data = []
    for view in VIEWS:
        row = dict(view=view)
        for metric, src, scale in [
                ("u_mm","center_u_mm",1), ("v_mm","center_v_mm",1), ("bend_mm","center_bend_mm",1),
                ("eps_top_pct","center_eps_track1",100), ("eps_middle_pct","center_eps_track2",100),
                ("eps_bottom_pct","center_eps_track3",100)]:
            on, off = float(water[view][src])*scale, float(fixed[view][src])*scale
            row["compensated_"+metric] = on
            row["fixed_pose_"+metric] = off
            row["fixed_minus_compensated_"+metric.replace("_pct","_pp")] = off - on
        data.append(row)
    with (dest / "water_comparison.csv").open("w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=data[0].keys()); w.writeheader(); w.writerows(data)


def main():
    ref = ROOT / "reference"
    dic = ROOT / "dic" / "results"
    primary = "loaded_minus_unloaded"
    with (ref / "load_masses.csv").open(newline="", encoding="utf-8-sig") as src:
        masses = {r["component"]: float(r["measured_g"]) for r in csv.DictReader(src)}
    metal_g, water_g = masses["metal"], masses["filled_bottle_including_container"]
    total_g = metal_g + water_g
    g = 9.80665  # Standard gravity in m/s².
    metal = by_view(measurements(ref / "metal_only_summary.csv", primary))
    water = by_view(measurements(dic / "dic_summary.csv", primary))
    compare_motion(water, primary)
    repeats = measurements(dic / "dic_summary.csv", "unloaded_repeat") + measurements(dic / "dic_summary.csv", "loaded_repeat")
    rows = []
    for view in VIEWS:
        a, b = metal[view], water[view]
        old, new = float(a["center_bend_mm"]), float(b["center_bend_mm"])
        row = dict(view=view, metal_g=metal_g, filled_bottle_g=water_g, combined_g=total_g,
                   metal_weight_N=metal_g*g/1000, added_weight_N=water_g*g/1000,
                   combined_weight_N=total_g*g/1000, weight_ratio=total_g/metal_g,
                   metal_only_bend_mm=old, combined_bend_mm=new,
                   difference_mm=new-old, bend_ratio=new/old,
                   bend_increase_percent=100*(new-old)/old,
                   metal_only_center_v_mm=float(a["center_v_mm"]), combined_center_v_mm=float(b["center_v_mm"]),
                   combined_center_u_mm=float(b["center_u_mm"]), valid_nodes=int(b["accepted"]),
                   total_nodes=int(b["total"]), median_zncc=float(b["median_zncc"]),
                   max_abs_split_state_bend_mm=max(abs(float(r["center_bend_mm"])) for r in repeats if r["view"] == view))
        for i, label in enumerate(["top", "middle", "bottom"], start=1):
            row[f"combined_center_eps_{label}_percent"] = 100*float(b[f"center_eps_track{i}"])
        rows.append(row)
    with (ROOT / "load_comparison.csv").open("w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

    p1 = measurements(ref / "metal_only_profiles.csv", primary)
    p2 = measurements(dic / "dic_profiles.csv", primary)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.5), sharey=True)
    for ax, view, title in zip(axes, VIEWS, ["Front", "Left oblique", "Right oblique"]):
        ax.axhline(0, color="#607078", lw=.85)
        ax.axvspan(45,55,color="#e8e8e5",alpha=.7)
        for series, label, color in [(p1, f"Metal only ({metal_g:g} g)", "#216990"),
                                     (p2, f"Metal + filled bottle ({total_g:g} g)", "#aa472a")]:
            p = [r for r in series if r["view"] == view]
            ax.plot([float(r["length_fraction"])*100 for r in p], [float(r["bend_mm"]) for r in p],
                    color=color, linewidth=2.2, label=label)
        ax.set(title=title, xlim=(0,100),xlabel="Position along visible edge (%)")
        ax.grid(axis="y", alpha=.22); ax.spines[["top","right"]].set_visible(False)
    axes[0].invert_yaxis()
    axes[0].set_ylabel("Deflection relative to end bands (mm, down positive)")
    axes[0].legend(loc="lower center",bbox_to_anchor=(1.68,1.14),ncol=2,frameon=False)
    fig.subplots_adjust(left=.085,right=.98,top=.77,bottom=.18,wspace=.13)
    fig.savefig(ROOT / "load_comparison.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
