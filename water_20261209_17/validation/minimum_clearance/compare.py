"""Reconstruct the base from native tag outlines and measure front-edge clearance."""
import csv
import json
import sys
from pathlib import Path

import cv2 as cv
import matplotlib
import numpy as np
from scipy.optimize import least_squares

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
WATER = HERE.parent.parent
sys.path[:0] = [str(WATER), str(HERE.parent)]
import lower_edge
from rectify import edge_corners, gray, project

# Approximate outer corners of the left and right baseplate tags at 1/4 JPEG
# resolution, clockwise from the back-left corner. These two views seed the
# 3-D search. All final observations are refined on each original 8K image.
SEED_QUADS = {
    "IMG_20261209_172414.jpg": [
        [(572, 1254), (704, 1256), (672, 1290), (528, 1289)],
        [(1329, 1251), (1463, 1251), (1502, 1283), (1355, 1288)],
    ],
    "IMG_20261209_172636.jpg": [
        [(452, 1254), (567, 1262), (495, 1296), (373, 1286)],
        [(1189, 1294), (1341, 1304), (1336, 1343), (1171, 1338)],
    ],
}


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def fit_base_plane(geometry_to_measured):
    calibration = json.loads((WATER.parent / "calibration_20261209_1710/calibration.json").read_text())
    K, distortion = np.array(calibration["K"]), np.array(calibration["distortion"])
    poses, extrinsics = {}, {}
    for row in read_rows(WATER / "pose/camera_poses.csv"):
        rotation = np.array([[float(row[f"R{i}{j}"]) for j in (1, 2, 3)] for i in (1, 2, 3)])
        translation = np.array([float(row[name]) for name in ("tx", "ty", "tz")]) * geometry_to_measured
        name = row["filename"]
        extrinsics[name] = np.column_stack((rotation, translation))
        poses[name] = np.r_[cv.Rodrigues(rotation)[0].ravel(), translation]

    observations = []
    for name, quads in SEED_QUADS.items():
        uv = (np.array(quads, dtype=float).reshape(-1, 2) + 0.5) * 4 - 0.5
        observations.append(cv.undistortPoints(uv, K, distortion).reshape(-1, 2).T)
    xyz_h = cv.triangulatePoints(*(extrinsics[name] for name in SEED_QUADS), *observations)
    seed = (xyz_h[:3] / xyz_h[3]).T.copy()

    observed = []
    for name, pose in poses.items():
        im = gray(WATER.parent / "photo_water" / name)
        coarse = project(seed, pose, K, distortion).reshape(2, 4, 2)
        observed.append(np.vstack([edge_corners(im, quad) for quad in coarse]))
    observed = np.asarray(observed)

    def residual(params):
        points = params.reshape(-1, 3)
        return (np.array([project(points, pose, K, distortion) for pose in poses.values()]) - observed).ravel()

    fit = least_squares(residual, seed.ravel(), method="lm")
    if not fit.success:
        raise RuntimeError(fit.message)
    xyz = fit.x.reshape(-1, 3)
    center = xyz.mean(axis=0)
    normal = np.linalg.svd(xyz - center)[2][-1]
    if normal[1] < 0:  # world Y points down, toward the base
        normal *= -1
    offset = normal @ center
    squared_px = (fit.fun.reshape(len(poses), 2, 4, 2) ** 2).sum(axis=-1)
    return normal, offset, {
        "unit_down_normal_xyz": normal.tolist(),
        "offset_mm": float(offset),
        "frame_count": len(poses),
        "corner_count_3d": len(xyz),
        "tag_ids_left_right": [3, 7],
        "tag_reprojection_rms_px_left_right": np.sqrt(squared_px.mean(axis=(0, 2))).tolist(),
        "max_corner_distance_to_plane_mm": float(np.max(np.abs(xyz @ normal - offset))),
    }


def front_contours(grid, geometry_to_measured):
    a, b, c = json.loads((WATER / "pose/plane.json").read_text())["a_b_c"]
    x = grid["x_at_col1_mm"] + lower_edge.XS * grid["mm_per_pixel"]
    contours = {"unloaded": [], "loaded": []}
    for row in read_rows(WATER / "rectified/manifest.csv"):
        if row["view"] == "front":
            image = gray(WATER / "rectified" / row["image"])
            y = grid["y_at_row1_mm"] + lower_edge.lower_edge(image) * grid["mm_per_pixel"]
            points = np.column_stack((x, y, a * x + b * y + c)) * geometry_to_measured
            contours[row["state"]].append(points)
    if any(len(frames) != 4 for frames in contours.values()):
        raise ValueError("Expected four unloaded and four loaded frontal contours")
    return {state: np.mean(frames, axis=0) for state, frames in contours.items()}


def clearance_summary(contours, normal, offset):
    gaps = {state: offset - points @ normal for state, points in contours.items()}
    estimates = {}
    for state, gap in gaps.items():
        i = np.argmin(gap)
        estimates[state] = {
            "minimum_clearance_mm": float(gap[i]),
            "position_along_visible_face_percent": float(100 * lower_edge.FRACTION[i]),
        }
    return gaps, estimates, float(gaps["unloaded"].min() - gaps["loaded"].min())


def draw_comparison(clearances, readings, results):
    colors = {"unloaded": "#376a91", "loaded": "#b75031"}
    fig, (profile, bars) = plt.subplots(1, 2, figsize=(11.2, 4.1),
                                        gridspec_kw={"width_ratios": [1.65, 1]}, layout="constrained")
    for state, clearance in clearances.items():
        i = np.argmin(clearance)
        pos = 100 * lower_edge.FRACTION
        profile.plot(pos, clearance, color=colors[state], label=state.title(), lw=1.6)
        profile.plot(pos[i], clearance[i], "o", color=colors[state], ms=5)
        profile.annotate(f"{clearance[i]:.2f} mm", (pos[i], clearance[i]),
                         xytext=(0, -16), textcoords="offset points", ha="center", color=colors[state])
    profile.set(title="Gap along the visible front edge", xlabel="Position along visible face (%)",
                ylabel="Distance to fitted base plane (mm)", xlim=(0, 100))
    profile.margins(y=0.2)
    profile.legend(frameon=False, loc="upper right")
    draw = [results["measured_decrease_mm"], results["image_decrease_mm"]]
    bars.barh([1, 0], draw, color=["#5b6470", "#376a91"], height=0.44)
    for y, value in zip([1, 0], draw):
        bars.text(value + 0.07, y, f"{value:.2f}", va="center", fontweight="bold")
    bars.set(yticks=[1, 0], yticklabels=["Measured", "Image"], xlim=(0, max(draw) + 0.9),
             ylim=(-0.7, 1.7), xlabel="Unloaded minus loaded (mm)", title="Decrease in minimum clearance")
    bars.text(0.01, 0.02, f"Measured gap: {readings['unloaded_mm']:.2f} to {readings['loaded_mm']:.2f} mm",
              transform=bars.transAxes, fontsize=9, color="#414954")
    for ax in (profile, bars):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y" if ax is profile else "x", color="#dadde1", linewidth=0.65)
    fig.savefig(HERE / "minimum_clearance.png", dpi=180, facecolor="white")
    plt.close(fig)


def main():
    readings = json.loads((HERE / "measurements.json").read_text())
    grid = json.loads((WATER / "rectified/grid.json").read_text())
    # Tag 2 defines the native world coordinates of both the poses and grid.
    # Its corner map records the scale even in the original 30 mm dataset.
    corners = {int(row["corner"]): np.array([float(row[axis]) for axis in "XYZ"])
               for row in read_rows(WATER / "pose/tag_map_mm.csv") if int(row["id"]) == 2}
    native_side = np.linalg.norm(corners[2] - corners[1])
    if "tag_edge_mm" in grid and not np.isclose(grid["tag_edge_mm"], native_side):
        raise ValueError("The tag map and rectified grid use different length scales")
    measured_side = readings["tag_outer_edge_mm"]
    geometry_to_measured = measured_side / native_side
    contours = front_contours(grid, geometry_to_measured)
    plane = json.loads((HERE / "reference_base_plane.json").read_text())
    normal = np.array(plane["unit_down_normal_xyz"])
    offset = plane["offset_mm"] * measured_side / plane["source_tag_edge_mm"]
    clearances, primary, image_decrease = clearance_summary(contours, normal, offset)
    new_normal, new_offset, fit = fit_base_plane(geometry_to_measured)
    _, repeat, repeat_decrease = clearance_summary(contours, new_normal, new_offset)
    results = {"tag_edge_mm": measured_side, "reference_base_plane": "reference_base_plane.json",
               "reference_offset_at_measured_tag_scale_mm": offset, "image": primary,
               "native_image_repeat": {"base_plane_in_measured_frame": fit, "image": repeat,
                                       "image_decrease_mm": repeat_decrease}}
    measured_decrease = readings["unloaded_mm"] - readings["loaded_mm"]
    results.update(image_decrease_mm=float(image_decrease),
                   measured_decrease_mm=round(measured_decrease, 2),
                   image_minus_measured_mm=float(image_decrease - measured_decrease),
                   difference_relative_to_measurement_pct=float(100 * (image_decrease / measured_decrease - 1)))
    with (HERE / "comparison.json").open("w", encoding="utf-8", newline="\n") as file:
        file.write(json.dumps(results, indent=2) + "\n")
    draw_comparison(clearances, readings, results)
    print(f"Minimum gap decrease: image {image_decrease:.3f} mm, measured {measured_decrease:.2f} mm")


if __name__ == "__main__":
    main()
