"""Subset DIC on the metric speckled face. Run after rectification."""
import csv
import json
import sys
from pathlib import Path

import cv2 as cv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RECT = HERE.parent / "rectified"
sys.path.insert(0, str(HERE.parents[1] / "water_analysis" / "validation"))
from validate_water_displacement import summarize as optical_flow_check

sys.path.insert(0, str(HERE.parent))
from tag_scale import GRID_PITCH_MM as SCALE
RADIUS = 26
SEARCH = 76


def write_rows(filename, rows, out_dir=HERE):
    with (out_dir / filename).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def grid_points(roi):
    x, top, bottom = roi.T
    # Keep the 24-pixel column pitch and the original upper/middle/lower subsets.
    columns = np.linspace(x[0]+RADIUS+5, x[-1]-RADIUS-5,
                          round((x[-1]-x[0]-2*(RADIUS+5))/24)+1)
    points = []
    for column in columns:
        lower = np.interp(column, x, bottom) - RADIUS - 3
        upper = np.interp(column, x, top) + RADIUS + 3
        if lower <= upper:
            raise ValueError("Subset crosses boundary of speckled face")
        for ordinate in np.linspace(upper, lower, 3):
            points.append((round(column), round(ordinate)))
    return np.int32(points)


def peak(a, b, x, y, dx, dy, search):
    r = RADIUS
    if not (r <= x < a.shape[1]-r and r <= y < a.shape[0]-r):
        return np.nan, np.nan, np.nan, np.nan
    x0, x1 = max(r, x+dx-search), min(b.shape[1]-r-1, x+dx+search)
    y0, y1 = max(r, y+dy-search), min(b.shape[0]-r-1, y+dy+search)
    patch = a[y-r:y+r+1, x-r:x+r+1]
    if x1-x0 < 3 or y1-y0 < 3 or np.std(patch) < 6.375:
        return np.nan, np.nan, np.nan, np.nan
    surface = cv.matchTemplate(b[y0-r:y1+r+1, x0-r:x1+r+1], patch, cv.TM_CCOEFF_NORMED)
    _, value, _, (i,j) = cv.minMaxLoc(surface)
    if i == 0 or j == 0 or i == surface.shape[1]-1 or j == surface.shape[0]-1:
        return np.nan, np.nan, value, np.nan
    m = np.float64(surface[j-1:j+2,i-1:i+2])
    dxy = (m[2,2]-m[0,2]-m[2,0]+m[0,0])/4
    H = np.array([[m[1,2]-2*m[1,1]+m[1,0], dxy], [dxy,m[2,1]-2*m[1,1]+m[0,1]]])
    if H[0,0] >= 0 or np.linalg.det(H) < 1e-10:
        return np.nan, np.nan, value, np.nan
    offset = np.linalg.solve(H, -np.array([m[1,2]-m[1,0],m[2,1]-m[0,1]])/2)
    if np.max(np.abs(offset)) > 1:
        return np.nan, np.nan, value, np.nan
    surface[max(0,j-4):j+5,max(0,i-4):i+5] = -np.inf
    return x0+i+offset[0]-x, y0+j+offset[1]-y, value, value-float(surface.max())


def correlate(a, b, points):
    offsets = np.empty((len(points), 2))
    corr, gap, closure = np.full((3,len(points)),np.nan)
    for i,(x,y) in enumerate(points):
        dx,dy,corr[i],gap[i] = peak(a,b,x,y,0,0,SEARCH)
        offsets[i] = dx,dy
        if corr[i] >= .75 and gap[i] >= .015 and np.isfinite(dx):
            u,v = round(dx),round(dy)
            reverse = peak(b,a,x+u,y+v,-u,-v,12)
            closure[i] = np.hypot(dx+reverse[0],dy+reverse[1])
    good = closure <= .75
    return offsets, corr, gap, closure, good


def median(values):
    finite = values[np.isfinite(values)]
    return float(np.median(finite)) if len(finite) else np.nan


def compare(name, a, b, refpoints, material, frac, fields, profiles, summaries):
    uv,corr,gap,closure,good = correlate(a,b,refpoints)
    disp = np.where(good[:,None], uv*SCALE, np.nan)
    nx = len(material)//3
    fractions = frac[::3]
    vertical = np.array([median(z[:,1]) if np.isfinite(z[:,1]).sum() >= 2 else np.nan
                         for z in disp.reshape(nx,3,2)])
    bands = [(fractions>=l)&(fractions<=h)&np.isfinite(vertical)
             for l,h in [(.05,.15),(.45,.55),(.85,.95)]]
    if min(np.count_nonzero(band) for band in bands) < 2:
        raise ValueError(f"{name}: insufficient accepted columns in anchor or centre bands")
    left,center,right = bands
    vleft,vright = median(vertical[left]),median(vertical[right])
    lift = (fractions-median(fractions[left]))/(median(fractions[right])-median(fractions[left]))
    bend = vertical-vleft-lift*(vright-vleft)
    track = np.arange(len(material)) % 3
    strain = np.full(len(material), np.nan)
    for i in np.flatnonzero(good):
        # A 160-pixel gauge is 19.13 measured mm; require 120 pixels of coverage.
        dx_px = material[:,0] - material[i,0]
        use = good & (track == track[i]) & (np.abs(dx_px) <= 80)
        if use.sum() >= 5 and dx_px[use].min()<0<dx_px[use].max() and np.ptp(dx_px[use])>=120:
            strain[i] = np.polyfit(dx_px[use],uv[use,0],1)[0]
    for i,(xy,pt) in enumerate(zip(material,refpoints)):
        fields.append(dict(comparison=name,frac=frac[i],track=track[i]+1,
                           material_x_px=xy[0],material_y_px=xy[1],reference_x_px=pt[0],reference_y_px=pt[1],
                           raw_u_px=uv[i,0],raw_v_px=uv[i,1],accepted=int(good[i]),
                           zncc=corr[i],peak_gap=gap[i],roundtrip_px=closure[i],
                           u_mm=disp[i,0],v_mm=disp[i,1],apparent_exx=strain[i]))
    for i in range(nx):
        profiles.append(dict(comparison=name,length_fraction=fractions[i],down_mm=vertical[i],bend_mm=bend[i],
                             valid_patches=int(good[3*i:3*i+3].sum())))
    c_nodes = (frac>=.45)&(frac<=.55)
    summaries.append(dict(comparison=name,total=len(material),accepted=int(good.sum()),median_zncc=median(corr[good]),
                          median_roundtrip_px=median(closure[good]),left_down_mm=vleft,
                          center_down_mm=median(vertical[center]),right_down_mm=vright,
                          center_bend_mm=median(bend[center]),top_exx_pct=100*median(strain[(track==0)&c_nodes]),
                          mid_exx_pct=100*median(strain[(track==1)&c_nodes]),
                          bottom_exx_pct=100*median(strain[(track==2)&c_nodes])))
    # Interpolate solely to locate material patches in a loaded reference.
    # The next correlation independently tests every patch at its new position.
    filled = uv.copy()
    for level in range(3):
        use = (track==level)&good
        if use.sum()<2:
            raise ValueError(f"{name}: insufficient accepted points on depth track {level+1}")
        for axis in (0,1):
            filled[track==level,axis]=np.interp(frac[track==level],frac[use],uv[use,axis])
    return refpoints+np.rint(filled).astype(int)


def main(rectified=RECT, out_dir=HERE):
    """Run the unchanged DIC estimator on a separate rectification if supplied."""
    rectified, out_dir = Path(rectified), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cv.setNumThreads(3)
    grid = json.loads((rectified/"grid.json").read_text(encoding="utf-8-sig"))
    if not np.isclose(grid["mm_per_pixel"], SCALE):
        raise ValueError("Grid pitch is inconsistent with the measured tag scale and fixed subset coordinates")
    with (rectified/"manifest.csv").open(newline="",encoding="utf-8-sig") as src:
        rows = list(csv.DictReader(src))
    groups = {}
    for key in ["front_unloaded","front_loaded","left_loaded","right_loaded"]:
        files = sorted((r for r in rows if r["view"]+"_"+r["state"]==key),key=lambda r:r["filename"])
        if len(files)!=4:
            raise ValueError(f"Expected four photos in {key}, found {len(files)}")
        images = [cv.imread(str(rectified/r["image"]),cv.IMREAD_GRAYSCALE) for r in files]
        if any(im is None for im in images):
            raise FileNotFoundError(f"Missing rectified image in {key}")
        groups[key] = [np.rint(np.mean(batch,axis=0)).astype(np.uint8)
                       for batch in (images, images[:2], images[2:])]
    roi = np.loadtxt(HERE/"unloaded_face_roi.csv",delimiter=",",skiprows=1)
    material = grid_points(roi)
    frac = (material[:,0]-roi[0,0])/(roi[-1,0]-roi[0,0])
    fields,profiles,summary,flow = [],[],[],[]
    ref = groups["front_unloaded"]
    fig,ax=plt.subplots(figsize=(11,2.4),layout="constrained")
    ax.imshow(ref[0],cmap="gray",vmin=0,vmax=255)
    for level,color,label in [(0,"#078eba","Upper"),(1,"#e77511","Middle"),(2,"#a33d82","Lower")]:
        level_pts=material[level::3]
        ax.scatter(*level_pts.T,s=6,color=color,label=label)
    ax.plot(roi[:,0],roi[:,1],color="#56bb8d",lw=.8)
    ax.plot(roi[:,0],roi[:,2],color="#56bb8d",lw=.8)
    ax.set(xlim=(roi[0,0]-25,roi[-1,0]+25),ylim=(roi[:,2].max()+35,roi[:,1].min()-25),
           title="Subset centres on the unloaded face")
    ax.set_axis_off()
    ax.legend(loc="lower center",ncols=3,framealpha=.88,fontsize=8)
    fig.savefig(out_dir/"unloaded_face_roi.png",dpi=150)
    plt.close(fig)
    def run(name,a,b,pts):
        return compare(name,a,b,pts,material,frac,fields,profiles,summary)
    run("front_unloaded_repeat",ref[1],ref[2],material)
    loaded_points = {}
    # Existing independent speckle tracker accepts MATLAB one-based quad corners.
    quad = {"mm_per_px":SCALE,"tlx":roi[0,0]+1,"tly":roi[0,1]+1,"trx":roi[-1,0]+1,"try":roi[-1,1]+1,
            "brx":roi[-1,0]+1,"bry":roi[-1,2]+1,"blx":roi[0,0]+1,"bly":roi[0,2]+1}
    for view in ["front","left","right"]:
        group = groups[view+"_loaded"]
        loaded_points[view] = run(view+"_loaded_minus_front_unloaded",ref[0],group[0],material)
        run(view+"_loaded_repeat",group[1],group[2],loaded_points[view])
        run(view+"_early_pair",ref[1],group[1],material)
        run(view+"_late_pair",ref[2],group[2],material)
        if view != "front":
            run(view+"_loaded_minus_front_loaded",groups["front_loaded"][0],group[0],loaded_points["front"])
        values = optical_flow_check(ref[0],group[0],quad)
        flow.append(dict(zip(["view","detected","valid","n_left","n_mid","n_right","patch_corr","roundtrip_px",
                              "v_left_mm","v_mid_mm","v_right_mm","center_bend_mm"],[view,*values])))
    write_rows("fields.csv",fields,out_dir); write_rows("profiles.csv",profiles,out_dir)
    write_rows("summary.csv",summary,out_dir); write_rows("optical_flow.csv",flow,out_dir)
    fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
    for view,label,color in [("front","Front, same view","#126782"),("left","Left, front reference","#bd6e17"),
                             ("right","Right, front reference","#645aa6")]:
        sel=[r for r in profiles if r["comparison"]==view+"_loaded_minus_front_unloaded"]
        ax.plot([100*r["length_fraction"] for r in sel],[r["bend_mm"] for r in sel],
                label=label,color=color,linewidth=2 if view=="front" else 1.4)
    for lo,hi in [(5,15),(85,95)]:
        ax.axvspan(lo,hi,color="#7396a1",alpha=.12)
    ax.axhline(0,color="0.5",lw=.8)
    ax.invert_yaxis()
    ax.set(xlabel="Position along the speckled face (%)",ylabel="Downward deflection (mm)",
           title="Board deflection under the bottle load")
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.18); ax.legend(frameon=False)
    fig.savefig(out_dir/"bending_profiles.png",dpi=170)
    plt.close(fig)
    for row in summary:
        print(row["comparison"],row["accepted"],round(row["center_bend_mm"],4))


if __name__=="__main__":
    main()
