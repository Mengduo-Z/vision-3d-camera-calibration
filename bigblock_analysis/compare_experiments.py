"""Compare three measured foam-board loading conditions and the pose control."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
WATER = ROOT.parent / "water_analysis"
VIEWS = ("front", "left", "right")


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as dst:
        writer = csv.DictWriter(dst, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def primary(rows, view):
    return [r for r in rows if r["view"] == view and r["comparison"] == "loaded_minus_unloaded"]


def main():
    masses1 = {r["component"]: float(r["measured_g"]) for r in read(WATER/"reference/load_masses.csv")}
    masses2 = {r["component"]: float(r["measured_g"]) for r in read(ROOT/"load_masses.csv")}
    cases = [
        ("metal", masses1["metal"], 0, WATER/"reference/metal_only_summary.csv"),
        ("metal_bottle", masses1["metal"], masses1["filled_bottle_including_container"],
         WATER/"dic/results/dic_summary.csv"),
        ("large_metal_bottle", masses2["large_metal_block"], masses2["filled_bottle_including_container"],
         ROOT/"dic/results/dic_summary.csv"),
    ]
    table = []
    for label, metal, bottle_g, path in cases:
        data = read(path)
        for view in VIEWS:
            row, = primary(data, view)
            table.append(dict(condition=label,view=view,metal_g=metal,filled_bottle_g=bottle_g,
                              total_g=metal+bottle_g,weight_N=(metal+bottle_g)*0.00980665,
                              center_u_mm=float(row["center_u_mm"]),center_v_mm=float(row["center_v_mm"]),
                              center_bend_mm=float(row["center_bend_mm"]),
                              eps_top_percent=100*float(row["center_eps_track1"]),
                              eps_middle_percent=100*float(row["center_eps_track2"]),
                              eps_bottom_percent=100*float(row["center_eps_track3"]),
                              accepted=int(row["accepted"]),total=int(row["total"]),
                              median_zncc=float(row["median_zncc"]),
                              max_abs_split_state_bend_mm=max(abs(float(r["center_bend_mm"])) for r in data
                                  if r["view"]==view and r["comparison"].endswith("repeat"))))
    write(ROOT/"three_loads.csv",table)
    control = ROOT/"motion_control"
    fixed = read(control/"fixed_pose_summary.csv")
    current = read(cases[-1][3])
    differences = []
    for view in VIEWS:
        corrected, = primary(current,view)
        frozen, = primary(fixed,view)
        diff = dict(view=view)
        for out, key, scale in (("center_u_mm","center_u_mm",1),("center_v_mm","center_v_mm",1),
                                ("bend_mm","center_bend_mm",1),("top_eps_pct","center_eps_track1",100),
                                ("middle_eps_pct","center_eps_track2",100),("bottom_eps_pct","center_eps_track3",100)):
            on, off = float(corrected[key])*scale, float(frozen[key])*scale
            diff["pose_on_"+out] = on
            diff["pose_fixed_"+out] = off
            diff["fixed_minus_on_"+out.replace("_pct","_pp")] = off-on
        differences.append(diff)
    write(control/"comparison.csv",differences)

    fig,axes = plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    profiles=read(ROOT/"dic/results/dic_profiles.csv")
    for view, caption, color, marker in zip(VIEWS,("Front","Left oblique","Right oblique"),
            ("#165f79","#b84c2e","#485d36"),("o","s","^")):
        v=[r for r in table if r["view"] == view]
        axes[0].plot([r["weight_N"] for r in v],[r["center_bend_mm"] for r in v],marker=marker,
                     color=color,label=caption,linewidth=1.4,markersize=7,markerfacecolor="white",markeredgewidth=1.7)
        q=primary(profiles,view)
        axes[1].plot([100*float(r["length_fraction"]) for r in q],[float(r["bend_mm"]) for r in q],color=color,lw=2)
    forces = [r["weight_N"] for r in table if r["view"] == "front"]
    axes[0].set(title="Central deflection in the three experiments",
                xlabel="Applied weight (N)",ylabel="Downward central deflection (mm)",
                xticks=forces,xticklabels=[f"{force:.2f}" for force in forces])
    axes[0].legend(frameon=False)
    axes[1].set(title=f"Large block + bottle ({forces[-1]:.2f} N)",xlabel="Position along visible edge (%)",
                ylabel="Deflection relative to end bands (mm)",xlim=(0,100))
    axes[1].axhline(0,color="#697571",lw=.8); axes[1].invert_yaxis()
    for ax in axes:
        ax.grid(axis="y", alpha=.22); ax.spines[["top","right"]].set_visible(False)
    fig.savefig(ROOT/"three_loads.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
