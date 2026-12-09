"""Fit and cross-validate the December 9 checkerboard calibration in native JPEG pixels."""
import argparse
import csv
import json
from pathlib import Path

import cv2 as cv
import numpy as np
from PIL import Image


MODELS = {
    "pinhole": cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_FIX_K1 | cv.CALIB_FIX_K2 | cv.CALIB_FIX_K3,
    "radial1": cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_FIX_K2 | cv.CALIB_FIX_K3,
    "radial2": cv.CALIB_ZERO_TANGENT_DIST | cv.CALIB_FIX_K3,
    "radial3": cv.CALIB_ZERO_TANGENT_DIST,
    "radial2_tangential": cv.CALIB_FIX_K3,
    "radial3_tangential": 0,
}


def read_observations(path, photos, pitch):
    with path.open(encoding="utf-8-sig", newline="") as src:
        rows = list(csv.DictReader(src))
    filenames = sorted({row["filename"] for row in rows})
    photo_names = sorted(p.name for p in photos.iterdir() if p.suffix.lower() in (".jpg", ".jpeg"))
    if filenames != photo_names:
        raise ValueError("Photo list differs from the list of detected views")
    grids, objects, images, configs = [], [], [], set()
    for name in filenames:
        with Image.open(photos / name) as photo:
            exif = photo.getexif()
            lens = exif.get_ifd(34665)
            configs.add((photo.size, exif.get(274, 1), exif.get(272), float(lens[37386]), float(lens[41988])))
        view = [r for r in rows if r["filename"] == name]
        grid = np.array([(int(r["col"]), int(r["row"])) for r in view])
        points = np.float32([(float(r["u_px"]), float(r["v_px"])) for r in view])
        if (len(grid) != 54 or set(map(tuple, grid)) != {(c, r) for r in range(6) for c in range(9)}
                or not np.isfinite(points).all()):
            raise ValueError(f"Invalid grid or pixels in {name}")
        grids.append(grid)
        objects.append(np.float32(np.column_stack((grid * pitch, np.zeros(len(grid))))))
        images.append(points)
    if len(configs) != 1:
        raise ValueError(f"Mixed capture configurations: {configs}")
    size, orientation, camera, focal_mm, zoom = configs.pop()
    if orientation != 1:
        raise ValueError("Expected unrotated JPEG pixels")
    return filenames, grids, objects, images, size, camera, focal_mm, zoom


def fit(objects, images, size, flags):
    return cv.calibrateCamera(objects, images, size, None, None, flags=flags | cv.CALIB_USE_QR,
                              criteria=(cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_COUNT, 160, 1e-10))


def errors(obj, uv, rvec, t, K, dist):
    return cv.projectPoints(obj, rvec, t, K, dist)[0].reshape(-1, 2).astype(float) - uv


def rms(residual):
    return float(np.sqrt(np.mean(np.sum(residual ** 2, axis=1))))


def validate(objects, images, grids, size, flags, folds):
    heldout = [None] * len(images)
    fold_rms, fold_intrinsics = [], []
    for test in folds:
        train = [i for i in range(len(images)) if i not in test]
        _, K, dist, _, _ = fit([objects[i] for i in train], [images[i] for i in train], size, flags)
        fold_intrinsics.append({"K": K.tolist(), "distortion": dist.ravel().tolist()})
        for i in test:
            obj, uv = objects[i], images[i]
            even = grids[i].sum(axis=1) % 2 == 0
            residual = np.empty_like(uv, dtype=float)
            for use in (even, ~even):
                ok, rvec, t = cv.solvePnP(obj[use], uv[use], K, dist)
                if not ok:
                    raise ValueError("Unable to estimate held-out pose")
                residual[~use] = errors(obj[~use], uv[~use], rvec, t, K, dist)
            heldout[i] = residual
        fold_rms.append(rms(np.vstack([heldout[i] for i in test])))
    return {"rms_px": rms(np.vstack(heldout)), "fold_rms_px": fold_rms, "fold_intrinsics": fold_intrinsics,
            "per_view_rms_px": [rms(e) for e in heldout]}


def write_csv(path, header, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("photos", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent,
                        help="Directory containing observations.csv from detect_corners.py")
    parser.add_argument("--square-mm", type=float, default=30)
    args = parser.parse_args()
    if args.square_mm <= 0:
        parser.error("Expected positive square spacing")
    names, grids, objects, images, size, camera, focal_mm, zoom = read_observations(
        args.out / "observations.csv", args.photos, args.square_mm)
    folds = np.array_split(np.arange(len(images)), 5)
    scores = {model: validate(objects, images, grids, size, flags, folds) for model, flags in MODELS.items()}
    best = min(result["rms_px"] for result in scores.values())
    model = next(m for m in MODELS if scores[m]["rms_px"] <= best + 0.01)
    overall, K, dist, rotations, translations = fit(objects, images, size, MODELS[model])
    views, poses, corner_errors, norms = [], [], [], []
    origin = "Top-left true inner corner of the upright checkerboard. X right, Y down, Z into screen."
    for i, (name, grid, obj, uv, rvec, t) in enumerate(zip(names, grids, objects, images, rotations, translations)):
        R = cv.Rodrigues(rvec)[0]
        C = -R.T @ t
        e = errors(obj, uv, rvec, t, K, dist)
        lengths = np.linalg.norm(e, axis=1)
        norms.extend(lengths)
        holdout_rms = scores[model]["per_view_rms_px"][i]
        views.append({"filename": name, "n_corners": len(grid), "origin_reference": origin,
                      "R_board_to_camera": R.tolist(), "t_board_to_camera_mm": t.ravel().tolist(),
                      "camera_center_board_mm": C.ravel().tolist(), "rms_px": rms(e),
                      "holdout_rms_px": holdout_rms})
        poses.append([name, len(grid), *R.ravel(), *t.ravel(), *C.ravel(), rms(e), holdout_rms])
        for ij, xyz, pt, delta, length in zip(grid, obj, uv, e, lengths):
            corner_errors.append([name, *ij, *xyz, *pt, *delta, length])
    hull = cv.convexHull(np.vstack(images))
    bounds = np.vstack(images)
    result = {
        "image_size_wh": list(size), "camera_model_exif": camera, "focal_length_mm_exif": focal_mm,
        "digital_zoom_ratio_exif": zoom, "focus_MF_user_setting": 0.52, "square_mm": args.square_mm,
        "settings_source": "Camera model, focal length, zoom and size from JPEG; MF and square spacing supplied by operator.",
        "checkerboard_inner_cols_rows": [9, 6], "board_frame": origin,
        "coordinate_relation": "X_cam = R_board_to_camera * X_board + t_board_to_camera_mm",
        "pixel_origin": "Top-left pixel center = (0,0); raw JPEG axes right and down.",
        "model": model, "K": K.tolist(), "distortion_order": ["k1", "k2", "p1", "p2", "k3"],
        "distortion": dist.ravel().tolist(), "n_observations": len(norms), "rms_px": overall,
        "point_error_quantiles_px": dict(zip(["p50", "p95", "max"], np.percentile(norms, [50, 95, 100]).tolist())),
        "corner_hull_area_fraction": cv.contourArea(hull) / np.prod(size).item(),
        "corner_bounds_uv_px": [bounds.min(axis=0).tolist(), bounds.max(axis=0).tolist()],
        "validation": {"method": "Five contiguous chronological folds; intrinsics fit on other views. Per held-out view fit pose on one checkerboard parity, score the other, swap, pool squared 2D pixel errors.",
                       "selection": "Fewest free distortion coefficients within 0.01 px of best held-out RMS.",
                       "folds": [[names[i] for i in fold] for fold in folds], "models": scores},
        "views": views,
    }
    (args.out / "calibration.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    write_csv(args.out / "extrinsics_mm.csv",
              ["filename", "n_corners", *[f"R{r}{c}" for r in range(1,4) for c in range(1,4)],
               "tx_mm", "ty_mm", "tz_mm", "camera_X_board_mm", "camera_Y_board_mm", "camera_Z_board_mm",
               "fit_RMS_px", "holdout_RMS_px"], poses)
    write_csv(args.out / "corners.csv", ["file", "col_0", "row_0", "X_mm", "Y_mm", "Z_mm", "u_px_0", "v_px_0",
                                         "projected_minus_observed_u_px", "projected_minus_observed_v_px", "error_px"],
              corner_errors)
    print(model, "RMS", overall, "held out", scores[model]["rms_px"], "coverage", result["corner_hull_area_fraction"])
    print("K", K, "distortion", dist)


if __name__ == "__main__":
    cv.setNumThreads(3)
    main()
