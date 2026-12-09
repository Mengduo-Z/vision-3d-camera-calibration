"""Propagate the five chronological checkerboard refits through the frontal bottle measurement."""
import csv
import json
import sys
import tempfile
from pathlib import Path

import cv2 as cv
import numpy as np

HERE = Path(__file__).resolve().parent
WATER = HERE.parent
REPO = WATER.parent
sys.path.insert(0, str(WATER))
from dic import analyze
import rectify


def front_groups(files, poses, K, dist, plane):
    X, _, xyz = rectify.plane_grid(*plane[:2])
    xyz[:, 2] += plane[2]
    rectified = [rectify.remap(rectify.gray(path), xyz, p, K, dist, X.shape)
                 for path, p in zip(files[:8], poses[:8])]
    return [np.rint(np.mean(batch, axis=0)).astype(np.uint8)
            for batch in (rectified[:4], rectified[4:])]


def measure(groups, roi, refpoints=None):
    material = analyze.grid_points(roi)
    frac = (material[:, 0] - roi[0, 0]) / (roi[-1, 0] - roi[0, 0])
    summaries = []
    if refpoints is None:
        refpoints = material
    analyze.compare("frontal", *groups, refpoints, material, frac, [], [], summaries)
    return summaries[0]


def map_centers(uv, K, dist, pose, plane, grid_origin, pitch):
    """Intersect fixed native image rays with the alternative plane, then get rectified XY."""
    normalized = cv.undistortPointsIter(uv[:, None], K, dist, None, None,
                                       (cv.TERM_CRITERIA_COUNT | cv.TERM_CRITERIA_EPS, 100, 1e-12))
    R = rectify.matrix(pose)
    directions = np.column_stack((normalized.reshape(-1, 2), np.ones(len(uv)))) @ R
    center = -R.T @ pose[3:]
    normal = np.r_[-plane[:2], 1]
    distance = (plane[2] - center @ normal) / (directions @ normal)
    xyz = center + distance[:, None] * directions
    return (xyz[:, :2] - grid_origin) / pitch


def read_observations(files):
    with (WATER / "pose/tag_corners.csv").open(newline="", encoding="utf-8-sig") as src:
        rows = list(csv.DictReader(src))
    by_id = {(r["filename"], int(r["id"]), int(r["corner"])):
             [float(r["u_px_0"]), float(r["v_px_0"])] for r in rows}
    return np.array([[by_id[f.name, tag, corner] for tag in rectify.IDS for corner in range(1, 5)]
                     for f in files])


def main():
    cv.setNumThreads(3)
    cal = json.loads((REPO / "calibration_20261209_1710/calibration.json").read_text(encoding="utf-8"))
    fit = cal["validation"]["models"][cal["model"]]
    with (WATER / "dic/summary.csv").open(newline="", encoding="utf-8") as src:
        published = next(float(r["center_bend_mm"]) for r in csv.DictReader(src)
                         if r["comparison"] == "front_loaded_minus_front_unloaded")
    files = sorted((REPO / "photo_water").glob("*.jpg"))
    observations = read_observations(files)
    roi = np.loadtxt(WATER / "dic/unloaded_face_roi.csv", delimiter=",", skiprows=1)
    old = json.loads((REPO / "calibration_MF052_results/calibration.json").read_text(encoding="utf-8-sig"))
    old_K = np.array(old["K"])
    old_K[:2, :2] *= 2
    old_K[:2, 2] = 2 * (old_K[:2, 2] + .5) - .5
    old_model = {"K": old_K, "distortion": old["distortion"]}
    models = [("all", cal, [])]
    models.extend((f"omit_block_{i}", model, excluded) for i, (model, excluded) in
                  enumerate(zip(fit["fold_intrinsics"], cal["validation"]["folds"]), 1))
    models.append(("old_4096_scaled_2x_stress", old_model, []))
    grid = json.loads((WATER / "rectified/grid.json").read_text(encoding="utf-8"))
    origin = np.array([grid["x_at_col1_mm"], grid["y_at_row1_mm"]])
    pitch = grid["mm_per_pixel"]
    material = analyze.grid_points(roi)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for name, model, heldout in models:
            K, dist = np.array(model["K"]), np.array(model["distortion"])
            cv.setRNGSeed(0)
            xyz, poses = rectify.fit_bundle(observations, K, dist)
            errors = np.array([rectify.project(xyz, p, K, dist) - uv for p, uv in zip(poses, observations)])
            plane, stats = rectify.estimate_plane(files, poses, K, dist, Path(tmp))
            groups = front_groups(files, poses, K, dist, plane)
            summary = measure(groups, roi)
            bend = summary["center_bend_mm"]
            if name == "all":
                if not np.isclose(bend, published, atol=1e-5, rtol=0):
                    raise ValueError(f"Full model did not reproduce published result: {bend} vs {published}")
                xy = origin + pitch * material
                centers_xyz = np.column_stack((xy, xy @ plane[:2] + plane[2]))
                reference_uv = rectify.project(centers_xyz, poses[0], K, dist)
            centers = map_centers(reference_uv, K, dist, poses[0], plane, origin, pitch)
            shifts = np.linalg.norm(centers - material, axis=1) * pitch
            same_material = measure(groups, roi, np.rint(centers).astype(int))
            rows.append(dict(model=name,
                             first_excluded=heldout[0] if heldout else "",
                             last_excluded=heldout[-1] if heldout else "", fx=K[0, 0], fy=K[1, 1],
                             tag_reprojection_rms_px=np.sqrt(np.mean(np.sum(errors**2, axis=2))),
                             triangulated_matches=stats["unique_pair_matches"],
                             plane_depth_rms_mm=stats["depth_residual_rms_mm"],
                             accepted_subsets=summary["accepted"], center_down_mm=summary["center_down_mm"],
                             center_bend_mm=bend, delta_vs_full_mm=bend - published,
                             median_center_shift_mm=np.median(shifts), max_center_shift_mm=np.max(shifts),
                             common_material_accepted=same_material["accepted"],
                             common_material_bend_mm=same_material["center_bend_mm"],
                             common_material_delta_mm=same_material["center_bend_mm"] - published))
            print(rows[-1], flush=True)
    with (HERE / "calibration_folds.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
