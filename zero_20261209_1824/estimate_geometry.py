"""Fit the rigid-tag geometry and unloaded speckle plane for the zero-drift run."""
import argparse
import json
import sys
from pathlib import Path

import cv2 as cv
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / "water_20261209_17"))
import rectify as water


VIEWS = ("front", "left", "right", "low_front", "high_front", "high_right", "high_left")
STARTS = ("182422", "182503", "182531", "182743", "182843", "182925", "183000")
# Face-interior polygon on the first frontal image provisionally projected
# onto Z=0 at the standard metric grid. The dark fixture and silhouettes
# are excluded to estimate the depth from the face speckles alone.
SEED_POLYGON = np.int32([[134,156], [2158,115], [2164,251], [135,287]])


def describe_groups(files):
    if len(files) != 28 or tuple(f.stem[-6:] for f in files[::4]) != STARTS:
        raise ValueError("Expected seven chronological groups of four zero-drift images.")


def triangulate_pair(keys, descriptors, side, region, fit0, fit1, K, dist):
    side_keys, side_desc = cv.SIFT_create(nfeatures=12000, contrastThreshold=.025).detectAndCompute(side, region)
    if side_desc is None:
        raise ValueError("No descriptors in side image")
    neighbors = cv.BFMatcher().knnMatch(descriptors, side_desc, k=2)
    good = [a for a, b in neighbors if a.distance < .72 * b.distance]
    ref = np.float32([keys[m.queryIdx].pt for m in good])
    target = np.float32([side_keys[m.trainIdx].pt for m in good])
    _, use = cv.findHomography(ref, target, cv.RANSAC, 2.2)
    ref, target = ref[use.ravel().astype(bool)], target[use.ravel().astype(bool)]
    _, unique = np.unique(np.round(ref, 1), axis=0, return_index=True)
    ref, target = ref[unique], target[unique]
    rays, transforms = [], []
    for metric_pixels, pose in ((ref,fit0), (target,fit1)):
        xy = metric_pixels * water.GRID_PITCH_MM + np.array([40, -12]) * water.SCALE_FACTOR
        xyz = np.column_stack((xy, np.zeros(len(xy))))
        uv = water.project(xyz, pose, K, dist)
        rays.append(cv.undistortPoints(uv[:,None],K,dist).reshape(-1,2).T)
        transforms.append(np.column_stack((water.matrix(pose),pose[3:])))
    h = cv.triangulatePoints(*transforms,*rays)
    return (h[:3] / h[3]).T


def estimate_plane(files, poses, K, dist, output):
    x, _, flat = water.plane_grid(0, 0)
    def bitmap(i):
        return water.remap(water.gray(files[i]), flat, poses[i], K, dist, x.shape)
    mask = np.zeros(x.shape, dtype=np.uint8)
    cv.fillPoly(mask, [SEED_POLYGON], 255)
    reference = bitmap(0)
    keys, descriptors = cv.SIFT_create(nfeatures=12000, contrastThreshold=.025).detectAndCompute(reference, mask)
    search = cv.dilate(mask, np.ones((121,201),np.uint8))
    pairs = []
    # Use only G1/G2/G3 to fit depth. G5/G6/G7 provide independent
    # elevated-view correspondences for checking the frozen plane.
    for i in (4,8,16,20,24):
        cloud = triangulate_pair(keys, descriptors, bitmap(i), search, poses[0], poses[i], K, dist)
        pairs.extend((files[i].name, "fit" if i < 16 else "check", *pt) for pt in cloud)
    xyz = np.float64([r[2:] for r in pairs])
    fit = np.array([r[1] == "fit" for r in pairs])
    A = np.column_stack((xyz[:,:2], np.ones(len(xyz))))
    if fit.sum() < 60 or min(np.ptp(xyz[fit], axis=0)[:2] / (np.array([215,12]) * water.SCALE_FACTOR)) < 1:
        raise ValueError("Triangulated face matches do not cover the speckled face")
    plane = least_squares(lambda p: A[fit] @ p - xyz[fit,2], np.zeros(3),
                          loss="soft_l1", f_scale=.25 * water.SCALE_FACTOR).x
    err = A @ plane - xyz[:,2]
    water.table(output/"plane_tracks.csv",["second_view","usage","X_mm","Y_mm","Z_mm","plane_minus_observed_depth_mm"],
                [[*r,e] for r,e in zip(pairs,err)])
    stats = {}
    for file in sorted({r[0] for r in pairs}):
        use = np.array([r[0] == file for r in pairs])
        stats[file] = {"tracks":int(use.sum()), "depth_rms_mm":float(np.sqrt(np.mean(err[use]**2))),
                       "median_depth_residual_mm":float(np.median(err[use]))}
    water.save_json(output/"plane.json", {"equation":"Z = a X + b Y + c, millimetres in tag 2 frame.",
                    "tag_black_edge_mm":water.TAG_EDGE_MM,
                    "a_b_c":plane.tolist(),"first_view":files[0].name,"fit_views":[files[i].name for i in (4,8)],
                    "fit_tracks":int(fit.sum()), "fit_span_xy_mm":np.ptp(xyz[fit,:2],axis=0).tolist(),
                    "fit_depth_rms_mm":float(np.sqrt(np.mean(err[fit]**2))),
                    "check_tracks":int((~fit).sum()), "check_depth_rms_mm":float(np.sqrt(np.mean(err[~fit]**2))),
                    "by_second_view":stats})
    print("Plane",plane,"depth RMS fit/check", np.sqrt(np.mean(err[fit]**2)),np.sqrt(np.mean(err[~fit]**2)), flush=True)


def export_geometry(files, xyz, poses, obs, K, dist, output):
    corners, extrinsics = [], []
    for i, (f,p,img) in enumerate(zip(files,poses,obs)):
        R = water.matrix(p)
        C = -R.T @ p[3:]
        yaw = np.degrees(np.arctan2(R[2,0],R[2,2]))
        pitch = np.degrees(np.arcsin(R[2,1]))
        delta = water.project(xyz,p,K,dist) - img
        extrinsics.append([f.name,i//4+1,VIEWS[i//4],"unloaded",*R.ravel(),*p[3:],*C,yaw,pitch,
                           np.sqrt(np.mean((delta**2).sum(axis=1)))])
        for j,(pt,err) in enumerate(zip(img,delta)):
            corners.append([f.name,water.IDS[j//4],j%4+1,*pt,*err])
    water.table(output/"camera_poses.csv",["filename","group","view","state",*[f"R{r}{c}" for r in range(1,4) for c in range(1,4)],
                "tx","ty","tz","Cx","Cy","Cz","yaw_right_deg","pitch_down_deg","reprojection_rms_px"],extrinsics)
    water.table(output/"tag_corners.csv",["filename","id","corner","u_px_0","v_px_0",
                "projected_minus_observed_u_px","projected_minus_observed_v_px"],corners)
    water.table(output/"tag_map_mm.csv",["id","corner","X","Y","Z"],
                [[water.IDS[j//4],j%4+1,*p] for j,p in enumerate(xyz)])


def tag_holdout(files, obs, K, dist, output):
    rows = []
    for group, view in enumerate(VIEWS):
        in_group = np.arange(len(files))//4 == group
        xyz, _ = water.fit_bundle(obs[~in_group], K, dist)
        for i in np.flatnonzero(in_group):
            for j, tag in enumerate(water.IDS):
                inactive = np.arange(len(xyz))//4 == j
                ok,r,t = cv.solvePnP(xyz[~inactive],obs[i,~inactive],K,dist)
                if not ok:
                    raise ValueError(f"{files[i].name}: failed three-tag pose")
                delta = water.project(xyz[inactive],np.r_[r.ravel(),t.ravel()],K,dist)-obs[i,inactive]
                rows.append([files[i].name,group+1,view,tag,np.sqrt(np.mean((delta**2).sum(axis=1)))])
    water.table(output/"heldout_tag_rms.csv",["filename","group","view","withheld_tag","rms_px"],rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photos", type=Path, default=REPO/"photo_zero")
    parser.add_argument("--out", type=Path, default=HERE/"pose")
    args = parser.parse_args()
    files = sorted(args.photos.glob("*.jpg"))
    describe_groups(files)
    args.out.mkdir(parents=True,exist_ok=True)
    cal = json.loads((REPO/"calibration_20261209_1710/calibration.json").read_text())
    K, dist = np.array(cal["K"]), np.array(cal["distortion"])
    cv.setNumThreads(3)
    cv.setRNGSeed(0)
    obs = water.detect(files)
    xyz, poses = water.fit_bundle(obs,K,dist)
    export_geometry(files,xyz,poses,obs,K,dist,args.out)
    estimate_plane(files,poses,K,dist,args.out)
    tag_holdout(files,obs,K,dist,args.out)


if __name__ == "__main__":
    main()
