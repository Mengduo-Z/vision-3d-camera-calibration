"""Propagate pose and face-depth changes through the published frontal DIC tracks.

The same physical correspondences and fractional observation bands are retained.
A group's four framewise ray intersections receive equal weight, consistent with
tracking the group's mean image. This is a geometry sensitivity test.
"""
import csv
import json
import sys
from pathlib import Path

import cv2 as cv
import numpy as np
from scipy.optimize import least_squares
from calibration_folds import front_groups, measure

HERE = Path(__file__).resolve().parent
RUN = HERE.parent
sys.path.insert(0, str(RUN))
from rectify import fit_bundle, project
from tag_scale import SCALE_FACTOR


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def values(rowset, names):
    return np.array([[float(r[k]) for k in names] for r in rowset])


def world_xy(uv, pose, K, dist, plane, dz):
    rays = cv.undistortPointsIter(uv.reshape(-1, 1, 2), K, dist, None, None,
                                  (cv.TERM_CRITERIA_COUNT | cv.TERM_CRITERIA_EPS, 80, 1e-13))
    R = cv.Rodrigues(pose[:3])[0]
    center = -R.T @ pose[3:]
    rays = np.column_stack((rays.reshape(-1, 2), np.ones(len(uv)))) @ R
    normal = np.r_[-plane[:2], 1]
    distance = (plane[2] + dz - center @ normal) / (rays @ normal)
    return (center + distance[:, None] * rays)[:, :2]


def fit_poses(xyz, img, K, dist, use):
    poses = []
    for uv in img:
        ok, r, t = cv.solvePnP(xyz[use], uv[use], K, dist)
        if not ok:
            raise RuntimeError("Pose fit failed")
        poses.append(np.r_[r.ravel(), t.ravel()])
    return poses


def metric(y_motion, fractions):
    vertical = np.median(y_motion.reshape(-1,3), axis=1)
    f = fractions[::3]
    l, c, r = [(f>=a)&(f<=b) for a,b in [(0.05,0.15),(0.45,0.55),(0.85,0.95)]]
    yleft, yright = np.median(vertical[l]), np.median(vertical[r])
    lift = (f - np.median(f[l])) / (np.median(f[r]) - np.median(f[l]))
    return float(np.median(vertical[c] - yleft - lift[c] * (yright - yleft)))


def main():
    pose_dir = RUN / "pose"
    cal = json.loads((RUN.parent/"calibration_20261209_1710"/"calibration.json").read_text())
    K, dist = np.array(cal["K"]), np.array(cal["distortion"])
    plane = np.array(json.loads((pose_dir/"plane.json").read_text())["a_b_c"])
    cam = rows(pose_dir/"camera_poses.csv")
    assert [(r["view"],r["state"]) for r in cam[:8]] == [("front","unloaded")]*4 + [("front","loaded")]*4
    poses = []
    for row in cam[:8]:
        R = values([row],[f"R{i}{j}" for i in range(1,4) for j in range(1,4)]).reshape(3,3)
        poses.append(np.r_[cv.Rodrigues(R)[0].ravel(), values([row], ["tx","ty","tz"]).ravel()])
    field = [r for r in rows(RUN/"dic"/"fields.csv") if r["comparison"] == "front_loaded_minus_front_unloaded"]
    assert len(field) == 255 and all(r["accepted"] == "1" for r in field)
    grid = json.loads((RUN/"rectified"/"grid.json").read_text())
    ref = values(field, ["reference_x_px","reference_y_px"]) * grid["mm_per_pixel"] + [
        grid["x_at_col1_mm"], grid["y_at_row1_mm"]]
    target = ref + values(field,["u_mm","v_mm"])
    fractions = values(field,["frac"]).ravel()
    native = []
    for i, p in enumerate(poses):
        xy = ref if i < 4 else target
        xyz = np.column_stack((xy, xy @ plane[:2] + plane[2]))
        native.append(project(xyz, p, K, dist))

    def bend(trial_poses, trial_plane=plane, unloaded_dz=0, loaded_dz=0):
        positions = [world_xy(uv, p, K, dist, trial_plane, unloaded_dz if i<4 else loaded_dz)
                     for i,(uv,p) in enumerate(zip(native,trial_poses))]
        displacement = np.mean(positions[4:],axis=0)-np.mean(positions[:4],axis=0)
        return metric(displacement[:,1], fractions)

    baseline = bend(poses)
    published = next(float(r["center_bend_mm"]) for r in rows(RUN/"dic"/"summary.csv")
                     if r["comparison"]=="front_loaded_minus_front_unloaded")
    assert abs(baseline-published) < 1e-8
    output = []

    files = [RUN.parent/"photo_water"/r["filename"] for r in cam]
    roi = np.loadtxt(RUN/"dic"/"unloaded_face_roi.csv",delimiter=",",skiprows=1)
    def record(label, data, refit_poses=None):
        redetected = ""
        if refit_poses is not None:
            groups = front_groups(files, refit_poses, K, dist, plane)
            remapped = np.mean([world_xy(uv,p,K,dist,plane,0) for uv,p in
                                zip(native[:4],refit_poses[:4])],axis=0)
            origin = [grid["x_at_col1_mm"],grid["y_at_row1_mm"]]
            centers = np.rint((remapped-origin)/grid["mm_per_pixel"]).astype(int)
            summary = measure(groups,roi,centers)
            assert summary["accepted"] == len(field)
            redetected = summary["center_bend_mm"]
        output.append([label, data, data-baseline, redetected])

    record("all_four_tags_original_plane", baseline)
    tagmap = rows(pose_dir/"tag_map_mm.csv")
    xyz = values(tagmap,["X","Y","Z"])
    ids = np.array([int(r["id"]) for r in tagmap])
    corner_rows = rows(pose_dir/"tag_corners.csv")
    obs = []
    for row in cam:
        cr = [q for q in corner_rows if q["filename"] == row["filename"]]
        assert [(q["id"],q["corner"]) for q in cr] == [(q["id"],q["corner"]) for q in tagmap]
        obs.append(values(cr, ["u_px_0","v_px_0"]))
    obs = np.array(obs)
    for tag in dict.fromkeys(ids):
        p = fit_poses(xyz,obs[:8],K,dist,ids!=tag)
        record(f"leave_tag_{tag}_out_of_each_front_pose",bend(p), p if tag==0 else None)
    for group in range(4):
        train = np.arange(len(cam))//4 != group
        partial_map, _ = fit_bundle(obs[train], K, dist)
        p = fit_poses(partial_map,obs[:8],K,dist,np.ones(len(ids),dtype=bool))
        record(f"refit_tag_map_without_group_{group+1}",bend(p), p if group==3 else None)

    tracks = rows(pose_dir/"plane_tracks.csv")
    for name in sorted({r["second_view"] for r in tracks}):
        cloud = values([r for r in tracks if r["second_view"] == name], ["X_mm","Y_mm","Z_mm"])
        A = np.column_stack((cloud[:,:2], np.ones(len(cloud))))
        fitted = least_squares(lambda p: A@p-cloud[:,2], plane, loss="soft_l1",f_scale=.25*SCALE_FACTOR)
        record(f"common_plane_from_front_and_{Path(name).stem}",bend(poses,fitted.x))
    for dz in (-1,1):
        record(f"common_depth_offset_{dz:+}mm",bend(poses,unloaded_dz=dz,loaded_dz=dz))
        record(f"unloaded_only_uniform_depth_offset_{dz:+}mm",bend(poses,unloaded_dz=dz))
        # A hypothetical differential depth shift confined to the middle. Both
        # endpoint bands are flat; the central observed band is displaced by dz.
        center_weight = np.clip(np.minimum(fractions-.15,.85-fractions)/.30,0,1)
        center_weight = (1-np.cos(np.pi*center_weight))/2
        record(f"unloaded_only_central_depth_offset_{dz:+}mm",bend(poses,unloaded_dz=dz*center_weight))

    with (HERE/"pose_plane.csv").open("w",newline="",encoding="utf-8") as file:
        writer=csv.writer(file,lineterminator="\n")
        writer.writerow(["scenario","frontal_bend_mm","change_from_published_mm","rerun_raw_dic_bend_mm"])
        writer.writerows(output)
    for row in output:
        print(*row)
    # Native vertical pixel to vertical world distance in the central DIC band.
    center = (fractions>=.45)&(fractions<=.55)
    local_scale = []
    for uv,p in zip(native,poses):
        high = world_xy(uv[center]+[0,.5],p,K,dist,plane,0)
        low = world_xy(uv[center]-[0,.5],p,K,dist,plane,0)
        local_scale.extend(high[:,1]-low[:,1])
    print("Central pixel derivative dY/dv mm per native px (min, median, max)",
          np.quantile(local_scale,[0,.5,1]))


if __name__=="__main__":
    main()
