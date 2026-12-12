"""Compare MATLAB rectification with the original OpenCV branch using the same DIC."""
import csv
import importlib.util
import json
from pathlib import Path
import sys

WATER = Path(__file__).resolve().parent
OUT = WATER / "matlab"
# Optional local OpenCV install used by the original calibration workspace.
if importlib.util.find_spec("cv2") is None:
    local = WATER.parents[1] / ".calibration_runtime"
    if (local / "cv2").is_dir():
        sys.path.insert(0, str(local))
from dic import analyze
import cv2 as cv
import numpy as np
from matplotlib import pyplot as plt


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def by_key(path, *keys):
    records = rows(path)
    index = {tuple(row[k] for k in keys): row for row in records}
    if len(index) != len(records):
        raise ValueError(f"Duplicate keys in {path}")
    return index


def rectification_check():
    a, b = WATER / "rectified", OUT / "rectified"
    grids = [json.loads((d / "grid.json").read_text(encoding="utf-8-sig")) for d in (a, b)]
    for key in ["tag_edge_mm", "x_at_col1_mm", "y_at_row1_mm", "width_px", "height_px", "mm_per_pixel"]:
        np.testing.assert_allclose(grids[0][key], grids[1][key], rtol=0, atol=1e-10)
    manifest = by_key(a/"manifest.csv", "filename")
    checks = by_key(OUT/"projection_check.csv", "filename")
    if len(manifest) != 16 or manifest != by_key(b/"manifest.csv", "filename") or checks.keys() != manifest.keys():
        raise ValueError("Both runs must use the same 16 files, groups and poses.")
    results = []
    for key, row in manifest.items():
        images = [cv.imdecode(np.fromfile(d/row["image"], np.uint8), cv.IMREAD_UNCHANGED) for d in (a,b)]
        if any(im is None or im.shape != (601,2361) or im.dtype != np.uint8 for im in images):
            raise ValueError(f"Wrong image format in {row['image']}")
        diff = cv.absdiff(*images)
        results.append(dict(**checks[key], view=row["view"], state=row["state"],
                            gray_mae=float(diff.mean()), gray_rmse=float(np.sqrt(np.mean(diff.astype(float)**2))),
                            gray_p99=float(np.percentile(diff,99)), gray_max=int(diff.max()),
                            gray_within_one_pct=100*float(np.mean(diff<=1))))
    analyze.write_rows("image_comparison.csv", results, OUT)
    print("16 frames: mean gray MAE %.5f, pooled gray RMSE %.5f, max projection difference %.3g px" %
          (np.mean([r["gray_mae"] for r in results]),np.sqrt(np.mean([r["gray_rmse"]**2 for r in results])),
           max(float(r["projection_delta_max_px"]) for r in results)))


def measurement_check():
    def pair(file, *fields):
        a,b = [by_key(d/"dic"/file, "comparison", *fields) for d in (WATER, OUT)]
        if a.keys()!=b.keys():
            raise ValueError(f"{file}: different point sets or comparisons")
        return a,b

    sa,sb = pair("summary.csv")
    fa,fb = pair("fields.csv","material_x_px","material_y_px")
    pa,pb = pair("profiles.csv","length_fraction")
    summaries,profiles=[],[]
    for (name,), x in sa.items():
        y = sb[(name,)]
        common = [k for k in fa if k[0]==name and fa[k]["accepted"]==fb[k]["accepted"]=="1"]
        r=dict(comparison=name,python_n=int(x["accepted"]),matlab_n=int(y["accepted"]),common_n=len(common))
        if not common or r["common_n"]!=r["python_n"] or r["common_n"]!=r["matlab_n"]:
            raise ValueError(f"{name}: accepted points changed. Recompute summary on the common set.")
        for metric in ("center_down_mm","center_bend_mm","top_exx_pct","mid_exx_pct","bottom_exx_pct"):
            p,m=float(x[metric]),float(y[metric])
            r["python_"+metric]=p
            r["matlab_"+metric]=m
            r["delta_"+metric.replace("_pct","_pp")]=m-p
        du,dv=[np.array([float(fb[k][c])-float(fa[k][c]) for k in common]) for c in ("u_mm","v_mm")]
        r["vector_diff_rms_mm"]=np.sqrt(np.mean(du**2+dv**2))
        r["vector_diff_max_mm"]=np.max(np.hypot(du,dv))
        keys=sorted((k for k in pa if k[0]==name),key=lambda k:float(k[1]))
        delta=[]
        for key in keys:
            p,m=float(pa[key]["bend_mm"]),float(pb[key]["bend_mm"])
            delta.append(m-p)
            profiles.append(dict(comparison=name,position_pct=100*float(key[1]),python_bend_mm=p,
                                 matlab_bend_mm=m,delta_bend_mm=m-p))
        r["profile_rmse_mm"]=np.sqrt(np.mean(np.square(delta)))
        r["profile_max_abs_mm"]=np.max(np.abs(delta))
        summaries.append(r)
    analyze.write_rows("comparison.csv",summaries,OUT)
    analyze.write_rows("profile_comparison.csv",profiles,OUT)
    return summaries,profiles


def plot(summary,profiles):
    fig,axes=plt.subplots(2,3,figsize=(13,6.3),sharex=True,sharey="row",
                          gridspec_kw={"height_ratios":[2,1]},layout="constrained")
    fig.suptitle("Water load   /   Rectification in MATLAB and OpenCV",weight="bold",fontsize=16)
    for i,view in enumerate(("front","left","right")):
        name=view+"_loaded_minus_front_unloaded"
        case=next(s for s in summary if s["comparison"]==name)
        print(f"{view:5s}  Python {case['python_center_bend_mm']:.7f} mm  "
              f"MATLAB {case['matlab_center_bend_mm']:.7f} mm  "
              f"delta {case['delta_center_bend_mm']:+.7f} mm")
        x,p,m=np.array([[r[k] for k in ("position_pct","python_bend_mm","matlab_bend_mm")]
                        for r in profiles if r["comparison"]==name]).T
        a,b=axes[:,i]
        a.set_title(["Front","Left oblique","Right oblique"][i],loc="left",weight="bold",pad=10)
        a.plot(x,p,color="#17577f",lw=2.8,label="OpenCV")
        a.plot(x,m,color="#cf521d",lw=1.7,ls="--",label="MATLAB")
        b.plot(x,1000*(m-p),color="#00786e",lw=1.3)
        b.set_xlabel("Position along visible edge (%)")
        b.set_title("Center difference   %+.5f mm" % case["delta_center_bend_mm"],fontsize=10)
        for ax in (a,b):
            ax.set(xlim=(0,100),xticks=[0,25,50,75,100])
            ax.axhline(0,color="#7b8998",lw=.8,zorder=0)
            for x0 in [5,45,85]:
                ax.axvspan(x0,x0+10,color="#eef3f6",zorder=-1)
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y",color="#dee6ec",lw=.6)
            ax.set_axisbelow(True)
    axes[0,0].set_ylabel("Relative deflection (mm)")
    axes[1,0].set_ylabel("MATLAB minus OpenCV\n(µm)")
    axes[0,0].legend(loc="lower center",ncol=2,frameon=False)
    fig.savefig(OUT/"rectification_comparison.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    rectification_check()
    analyze.main(OUT/"rectified",OUT/"dic")
    plot(*measurement_check())
