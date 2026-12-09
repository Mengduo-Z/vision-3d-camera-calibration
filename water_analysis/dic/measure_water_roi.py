"""Transfer the visible unloaded face corners using matched material speckles.

Run after water camera poses have been calculated. Requires NumPy and OpenCV.
The six source images are the three unloaded matching views from each session.
Use --photos to select the directory containing the new water photographs.
"""
import argparse
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
VIEWS = [
    ("front", "145647", "154500", [[793,1628],[2933,1676],[2925,1836],[797,1793]]),
    ("left", "150149", "154211", [[1466,1677],[3214,1662],[3196,1798],[1472,1846]]),
    ("right", "150433", "154823", [[1014,1562],[2640,1682],[2638,1835],[1019,1687]]),
]


def filename(code):
    return f"IMG_20261209_{code}.jpg"


def undistort(uv, K, dist):
    return cv.undistortPoints(np.float64(uv).reshape(-1,1,2), K, dist, P=K).reshape(-1,2)


def match_vertices(old_dir, new_dir, K, dist, views=VIEWS):
    found = {}
    diagnostics = []
    for view, old_code, new_code, vertices in views:
        old_corners = np.int32(vertices)
        old = cv.imread(str(old_dir / filename(old_code)), cv.IMREAD_GRAYSCALE)
        new = cv.imread(str(new_dir / filename(new_code)), cv.IMREAD_GRAYSCALE)
        if old is None or new is None:
            raise FileNotFoundError(f"Missing unloaded photographs for {view}")
        # Restrict reference keypoints to the material surface. Masking the
        # source keeps the static support from setting the deformation ROI.
        mask = np.zeros_like(old)
        cv.fillConvexPoly(mask, old_corners, 255)
        mask = cv.erode(mask, np.ones((17,17), np.uint8))
        y0, y1 = old_corners[:,1].min()-25, old_corners[:,1].max()+26
        # Broad horizontal band includes the full speckle face in these views.
        top, bottom = 1150, 2370
        sift = cv.SIFT_create(contrastThreshold=0.025)
        a, da = sift.detectAndCompute(old[y0:y1], mask[y0:y1])
        b, db = sift.detectAndCompute(new[top:bottom], None)
        matcher = cv.BFMatcher()
        forward = [m for m,n in matcher.knnMatch(da,db,k=2) if m.distance < .75*n.distance]
        back = {m.queryIdx:m.trainIdx for m,n in matcher.knnMatch(db,da,k=2)
                if m.distance < .75*n.distance}
        pairs = [m for m in forward if back.get(m.trainIdx)==m.queryIdx]
        f = undistort(np.array([a[m.queryIdx].pt for m in pairs])+[0,y0],K,dist)
        t = undistort(np.array([b[m.trainIdx].pt for m in pairs])+[0,top],K,dist)
        H, inlier = cv.findHomography(f,t,cv.USAC_MAGSAC,3)
        if H is None or int(inlier.sum())<30:
            raise ValueError(f"{view}: insufficient speckle matches")
        ok = inlier.ravel().astype(bool)
        predicted = cv.perspectiveTransform(f.reshape(-1,1,2), H).reshape(-1,2)
        err = np.linalg.norm(predicted[ok]-t[ok],axis=1)
        found[view] = cv.perspectiveTransform(undistort(old_corners,K,dist).reshape(-1,1,2),H).reshape(-1,2)
        diagnostics.append([view,filename(old_code),filename(new_code),int(ok.sum()),
                            np.ptp(f[ok,0]),np.median(err),np.percentile(err,95)])
    return found,diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photos", type=Path, default=ROOT/"photo_block_water")
    parser.add_argument("--analysis", type=Path, default=HERE.parent,
                        help="Directory containing pose/, dic/, and rectified/ for this session.")
    parser.add_argument("--rectified", type=Path, help="Override the default analysis/rectified output.")
    parser.add_argument("--unloaded-codes", nargs=3, metavar=("FRONT","LEFT","RIGHT"),
                        help="Filename times for this session's three unloaded reference frames.")
    args = parser.parse_args()
    if args.rectified is None:
        args.rectified = args.analysis/"rectified"
    views = VIEWS if args.unloaded_codes is None else [
        (v,old,code,corners) for (v,old,_,corners),code in zip(VIEWS,args.unloaded_codes)]
    c = json.loads((ROOT/"calibration_MF052_results"/"calibration.json").read_text())
    K, dist = np.array(c["K"]), np.array(c["distortion"])
    points, quality = match_vertices(ROOT/"photo_metal_block",args.photos,K,dist,views)
    with (args.analysis/"dic"/"roi_match_check.csv").open("w",newline="",encoding="utf-8") as stream:
        w=csv.writer(stream); w.writerow(["view","old_unloaded","water_unloaded" if args.unloaded_codes is None else "session_unloaded","inliers",
            "reference_horizontal_span_px","median_error_ideal_px","p95_error_ideal_px"])
        w.writerows(quality)
    geom=json.loads((HERE.parent/"reference"/"plane.json").read_text())
    p0=np.array(geom["plane_point_world_mm"]);n=np.array(geom["plane_normal_towards_front_camera"])
    org=np.array(geom["world_origin_mm"]); axes=np.array([geom["axis_x"],geom["axis_down"]])
    with (args.analysis/"pose"/"camera_poses.csv").open(encoding="utf-8-sig") as file:
        poses={row["file"]:row for row in csv.DictReader(file)}
    with (args.rectified/"roi.csv").open("w",newline="",encoding="utf-8") as stream:
        w=csv.writer(stream);w.writerow(["view","mm_per_px","tlx","tly","trx","try","brx","bry","blx","bly"])
        for view,_,new_code,_ in views:
            row=poses[filename(new_code)]
            R=np.array([float(row[f"R{i}{j}"]) for i in [1,2,3] for j in [1,2,3]]).reshape(3,3)
            center=np.array([float(row[k]) for k in ["Cx","Cy","Cz"]])
            rays=np.c_[(points[view]-K[:2,2])/np.diag(K)[:2],np.ones(4)]@R
            xyz=center+rays*((p0-center)@n/(rays@n))[:,None]
            grid=json.loads((args.rectified/"grid.json").read_text())
            pitch=grid["mm_per_pixel"]
            xy=((xyz-org)@axes.T-[grid["x_at_col1_mm"],grid["y_at_row1_mm"]])/pitch+1
            w.writerow([view,pitch,*xy.flatten()])
    for row in quality:
        print(row)


if __name__=="__main__":
    main()
