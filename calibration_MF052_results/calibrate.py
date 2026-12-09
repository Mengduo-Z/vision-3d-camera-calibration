"""Reproduce the checkerboard calibration. Dependencies: numpy, opencv-python."""
import argparse
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np


COLS, ROWS = 9, 6
GRID = np.mgrid[:COLS, :ROWS].T.reshape(-1, 2)
MODEL_FLAGS = {
    "radial2": cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_FIX_K3,
    "radial2_tangential": cv.CALIB_FIX_K3,
    "radial3_tangential": 0,
}


def detect(gray, seed=None):
    height, width = gray.shape
    pattern = (COLS, ROWS)
    if seed is not None:
        # Coarse corners of the visible lattice, independently obtained from
        # MATLAB detections. Sample the raw JPEG again for every final point.
        grid_frame = np.float32([[0, 0], [COLS-1, 0], [COLS-1, ROWS-1], [0, ROWS-1]])
        h = cv.getPerspectiveTransform(grid_frame, np.float32(seed).reshape(4, 2))
        corners = cv.perspectiveTransform(np.float32(GRID).reshape(-1, 1, 2), h)
        crit = (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_MAX_ITER, 80, 0.001)
        small = cv.resize(gray, None, fx=0.25, fy=0.25, interpolation=cv.INTER_AREA)
        rough = (corners + 0.5) * 0.25 - 0.5
        cv.cornerSubPix(small, rough, (8, 8), (-1, -1), crit)
        corners = (rough + 0.5) * 4.0 - 0.5
        # Original-image grid spacing exceeds 123 px even at the strongest
        # tilt. A broader window captures both edges of blurred intersections.
        cv.cornerSubPix(gray, corners, (39, 39), (-1, -1), crit)
        return corners
    for frac in [0.35, 0.6, 1.0]:
        small = cv.resize(gray, None, fx=frac, fy=frac, interpolation=cv.INTER_AREA) if frac < 1 else gray
        ok, corners = cv.findChessboardCornersSB(small, pattern, flags=cv.CALIB_CB_NORMALIZE_IMAGE)
        if ok:
            scale = np.float32([width / small.shape[1], height / small.shape[0]])
            corners = (corners + 0.5) * scale - 0.5
            cv.cornerSubPix(gray, corners, (9, 9), (-1, -1),
                            (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_MAX_ITER, 60, 0.001))
            grid = corners.reshape(ROWS, COLS, 2)
            # The physical screen is upright in all photos of this collection.
            if grid[-1, :, 1].mean() < grid[0, :, 1].mean():
                grid = grid[::-1]
            if grid[:, -1, 0].mean() < grid[:, 0, 0].mean():
                grid = grid[:, ::-1]
            return np.ascontiguousarray(grid.reshape(-1, 1, 2))
    raise ValueError("Checkerboard detection failed")


def fit(obj, points, size, flags):
    criteria = (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_MAX_ITER, 100, 1e-10)
    return cv.calibrateCamera([obj] * len(points), points, size, None, None,
                              flags=flags | cv.CALIB_USE_QR, criteria=criteria)


def rms(errors):
    return float(np.sqrt(np.mean(np.sum(errors ** 2, axis=-1))))


def residuals(obj, img, r, t, k, d):
    return (cv.projectPoints(obj, r, t, k, d)[0] - img).reshape(-1, 2)


def validate(obj, points, size, flags, folds):
    per_view = np.zeros(len(points))
    ks = []
    dists = []
    cv_folds = []
    mask = GRID.sum(axis=1) % 2 == 0
    for fold in folds:
        train = [p for i, p in enumerate(points) if i not in fold]
        _, k, d, _, _ = fit(obj, train, size, flags)
        ks.append(k.tolist())
        dists.append(d.flatten().tolist())
        for i in fold:
            errors = []
            # Estimate each validation view's pose on one disjoint half and
            # score the other. Swap halves so every corner is scored once.
            for use in (mask, ~mask):
                ok, r, t = cv.solvePnP(obj[use], points[i][use], k, d)
                if not ok:
                    raise ValueError("Validation pose failed")
                errors.extend(residuals(obj[~use], points[i][~use], r, t, k, d))
            per_view[i] = rms(np.asarray(errors))
        cv_folds.append(float(np.sqrt(np.mean(per_view[fold] ** 2))))
    return {"rms_px": float(np.sqrt(np.mean(per_view ** 2))), "fold_rms_px": cv_folds,
            "per_view_rms_px": per_view.tolist(), "fold_K": ks, "fold_distortion": dists}


def write_rows(path, headers, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.writer(file)
        writer.writerow(headers)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("photos", type=Path)
    parser.add_argument("--square-mm", type=float, default=30)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if args.square_mm <= 0:
        parser.error("square spacing must be positive")
    args.out.mkdir(parents=True, exist_ok=True)
    paths = sorted(p for p in args.photos.iterdir() if p.suffix.lower() in (".jpg", ".jpeg"))
    seeds = {}
    seed_path = Path(__file__).with_name("board_seeds.csv")
    if seed_path.exists():
        with seed_path.open(newline="") as file:
            for name, *uv in list(csv.reader(file))[1:]:
                seeds[name] = uv
    points = []
    size = None
    for path in paths:
        gray = cv.imdecode(np.fromfile(path, dtype=np.uint8), cv.IMREAD_GRAYSCALE | cv.IMREAD_IGNORE_ORIENTATION)
        if gray is None:
            raise ValueError(f"Unable to read {path}")
        if size is not None and gray.shape[::-1] != size:
            raise ValueError("Mixed image sizes")
        size = gray.shape[::-1]
        try:
            points.append(detect(gray, seeds.get(path.name)))
        except ValueError as exc:
            raise ValueError(f"{path.name}: {exc}") from exc
        print("Detected", path.name, flush=True)

    obj = np.zeros((ROWS * COLS, 3), np.float32)
    obj[:, :2] = GRID * args.square_mm
    rows = ([p.name, *xy.astype(int), *xyz, *uv] for p, hits in zip(paths, points)
            for xy, xyz, uv in zip(GRID, obj, hits[:, 0]))
    write_rows(args.out / "corners.csv", ["file", "col_0", "row_0", "X_mm", "Y_mm", "Z_mm", "u_px_0", "v_px_0"], rows)
    folds = np.array_split(np.arange(len(points)), 5)
    scores = {name: validate(obj, points, size, flags, folds) for name, flags in MODEL_FLAGS.items()}
    # Prefer the simplest model within 0.01 px of the best held-out RMS.
    best = min(v["rms_px"] for v in scores.values())
    model = next(n for n, result in scores.items() if result["rms_px"] <= best + 0.01)
    overall, k, d, rotations, translations = fit(obj, points, size, MODEL_FLAGS[model])
    extrinsics, details, errors = [], [], []
    for i, (path, image_pts, r, t) in enumerate(zip(paths, points, rotations, translations)):
        e = residuals(obj, image_pts, r, t, k, d)
        errors.extend(np.linalg.norm(e, axis=1))
        rot = cv.Rodrigues(r)[0]
        center = -rot.T @ t
        extrinsics.append([path.name, *rot.flatten(), *t.flatten(), *center.flatten(),
                           rms(e), scores[model]["per_view_rms_px"][i]])
        details.append({"filename": path.name, "R_board_to_camera": rot.tolist(),
                        "t_board_to_camera_mm": t.flatten().tolist(), "camera_center_board_mm": center.flatten().tolist(),
                        "rms_px": rms(e)})
    hull = cv.convexHull(np.vstack(points))
    result = {"focus_MF_user_setting": 0.52, "camera_model_exif": "vivo X500 Pro", "image_size_wh": list(size),
              "checkerboard_inner_cols_rows": [COLS, ROWS], "square_mm": args.square_mm,
              "board_frame": "Origin at top-left inner corner looking at upright screen, X right, Y down, Z into screen.",
              "camera_frame": "X right, Y down, Z forward; Xcamera = R * Xboard + t; center = -transpose(R) * t.",
              "pixel_origin": "Top-left pixel center = (0,0)", "model": model,
              "K": k.tolist(), "distortion_order": ["k1", "k2", "p1", "p2", "k3"],
              "distortion": d.flatten().tolist(), "rms_px": overall,
              "point_error_quantiles_px": dict(zip(["p50", "p95", "max"], np.percentile(errors, [50, 95, 100]).tolist())),
              "corner_hull_area_fraction": cv.contourArea(hull) / (size[0] * size[1]),
              "corner_bounds_uv_px": [np.min(hull, axis=0).flatten().tolist(), np.max(hull, axis=0).flatten().tolist()],
              "validation": {"method": "5 chronological contiguous held-out blocks; poses fitted/scored on complementary corner halves",
                             "folds": [[paths[i].name for i in fold] for fold in folds], "models": scores},
              "views": details}
    (args.out / "calibration.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf8")
    write_rows(args.out / "extrinsics_mm.csv",
               ["filename", *[f"R{row}{col}" for row in range(1,4) for col in range(1,4)], "tx_mm", "ty_mm", "tz_mm",
                "camera_X_board_mm", "camera_Y_board_mm", "camera_Z_board_mm", "fit_RMS_px", "holdout_RMS_px"], extrinsics)
    print(model, overall, {n: v["rms_px"] for n, v in scores.items()}, k, d)


if __name__ == "__main__":
    cv.setNumThreads(3)
    main()
