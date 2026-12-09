"""Reproduce the cross-mode checkerboard tests in comparison.md."""
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np


def load_run(folder):
    data = json.loads((folder / "calibration.json").read_text(encoding="utf-8-sig"))
    points = {}
    with (folder / "corners.csv").open(newline="", encoding="utf-8-sig") as file:
        for r in csv.DictReader(file):
            points.setdefault(r["file"], []).append([float(r[k]) for k in
                ("col_0", "row_0", "X_mm", "Y_mm", "Z_mm", "u_px_0", "v_px_0")])
    return data, {name: np.array(rows) for name, rows in points.items()}


def scaled_K(data, scale):
    K = np.array(data["K"], dtype=float)
    K[0, 0] *= scale
    K[1, 1] *= scale
    K[:2, 2] = scale * (K[:2, 2] + 0.5) - 0.5
    return K


def compare(test, source):
    data, photos = test
    other, old_points = source
    scale = data["image_size_wh"][0] / other["image_size_wh"][0]
    source_hull = cv.convexHull(np.float32(np.vstack(list(old_points.values()))[:, -2:]))
    scores = data["validation"]["models"][data["model"]]
    main_fold = scores.get("fold_intrinsics")
    if main_fold is None:
        main_fold = [{"K": k, "distortion": d} for k, d in zip(scores["fold_K"], scores["fold_distortion"])]
    obs_outside, totals = [], [[], []]
    for intr, filenames in zip(main_fold, data["validation"]["folds"]):
        for name in filenames:
            pts = photos[name]
            xyz, uv = np.ascontiguousarray(pts[:, 2:5]), np.ascontiguousarray(pts[:, -2:])
            even = pts[:, :2].sum(axis=1) % 2 == 0
            obs_outside.extend(cv.pointPolygonTest(source_hull, tuple(p), False) < 0
                               for p in (uv + 0.5) / scale - 0.5)
            for dest, (K, d) in zip(totals, [(intr["K"], intr["distortion"]),
                                              (scaled_K(other, scale), other["distortion"])]):
                K, d = np.asarray(K), np.asarray(d)
                squared = np.empty(len(pts))
                for use in (even, ~even):
                    ok, r, t = cv.solvePnP(xyz[use], uv[use], K, d)
                    if not ok:
                        raise ValueError(f"Unable to recover pose for {name}")
                    proj = cv.projectPoints(xyz[~use], r, t, K, d)[0].reshape(-1, 2)
                    squared[~use] = ((proj - uv[~use]) ** 2).sum(axis=1)
                dest.extend(squared)
    totals = np.array(totals)
    print("Test resolution", data["image_size_wh"], "native held-out / transferred RMS",
          np.sqrt(totals.mean(axis=1)))
    if any(obs_outside):
        print("Outside transferred calibration hull", sum(obs_outside), "points; RMS",
              np.sqrt(totals[:, obs_outside].mean(axis=1)))


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    old, new = load_run(folder.parent / "calibration_MF052_results"), load_run(folder)
    compare(new, old)
    compare(old, new)
