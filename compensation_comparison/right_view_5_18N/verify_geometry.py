"""Reproduce the 5.18 N right-view pose change and static-plane gauge checks."""

import csv
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
WATER = HERE.parents[1] / "water_analysis"
LAYERS = ("upper", "middle", "lower")
STATES = ("unloaded", "loaded")


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))


def write_csv(name, header, records):
    with (HERE / name).open("w", newline="", encoding="utf-8") as dst:
        writer = csv.writer(dst)
        writer.writerow(header)
        writer.writerows(records)


def pose(row):
    rotation = np.array([float(row[f"R{i}{j}"]) for i in (1, 2, 3) for j in (1, 2, 3)]).reshape(3, 3)
    translation = np.array([float(row[key]) for key in ("tx", "ty", "tz")])
    return rotation, -rotation.T @ translation


def pose_summary(groups, plane):
    angles, centres, distances = [], [], []
    normal = np.array(plane["plane_normal_towards_front_camera"])
    point = np.array(plane["plane_point_world_mm"])
    for state in STATES:
        rotations, positions = zip(*groups[state])
        centres.append(np.mean(positions, axis=0))
        # Polar mean of the per-frame rotations on SO(3), as in pose_summary.m.
        u, _, vh = np.linalg.svd(np.mean(rotations, axis=0))
        angles.append(u @ np.diag([1, 1, np.linalg.det(u @ vh)]) @ vh)
        distances.append(abs((centres[-1] - point) @ normal) / np.linalg.norm(normal))
    rays = np.array([r[2] for r in angles])
    yaw = np.degrees(np.arctan2(rays[:, 0], rays[:, 2]))
    tilt = np.degrees(np.arctan2(rays[:, 1], np.hypot(rays[:, 0], rays[:, 2])))
    cosine = (np.trace(angles[1] @ angles[0].T) - 1) / 2
    rotation_angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    scalar_metrics = [
        (name, "mm", values) for name, values in zip(("Cx", "Cy", "Cz"), np.array(centres).T)
    ] + [("optical_yaw_right", "deg", yaw), ("optical_tilt_down", "deg", tilt),
         ("distance_to_side_plane", "mm", distances)]
    rows = [("frame_count", "frames", len(groups["unloaded"]), len(groups["loaded"]), "")]
    for name, unit, (before, after) in scalar_metrics:
        rows.append((name, unit, before, after, after - before))
    rows.extend([("camera_centre_displacement", "mm", "", "", np.linalg.norm(centres[1] - centres[0])),
                 ("relative_rotation_angle", "deg", "", "", rotation_angle)])
    write_csv("pose_change.csv", ["quantity", "unit", "unloaded", "loaded", "loaded_minus_unloaded"], rows)


def frozen_plane_x(world, rotation, centre, frozen, origin, axes):
    """Image the fixed points at the moving pose and back-project at the frozen pose."""
    ref_rotation, ref_centre = frozen
    cam = (world - centre) @ rotation.T
    # Forward and inverse lens distortion, intrinsic scaling and principal point
    # cancel because both operations use the same calibration. Work in rays.
    rays = (cam / cam[:, 2, None]) @ ref_rotation
    normal = np.cross(axes[0], axes[1])
    depths = ((origin - ref_centre) @ normal) / (rays @ normal)
    if np.any(cam[:, 2] <= 0) or np.any(depths <= 0):
        raise ValueError("Gauge outside the front-facing camera geometry")
    return (ref_centre + depths[:, None] * rays - origin) @ axes[0]


def main():
    plane = json.loads((WATER / "reference/plane.json").read_text(encoding="utf-8"))
    frames = sorted(read_csv(HERE / "camera_poses.csv"), key=lambda row: row["file"])
    groups = {state: [pose(row) for row in frames if row["state"] == state] for state in STATES}
    if tuple(len(groups[state]) for state in STATES) != (12, 14) or len(frames) != 26:
        raise ValueError("Expected 12 unloaded and 14 loaded poses")
    frozen = groups["unloaded"][0]
    pose_summary(groups, plane)

    origin = np.array(plane["world_origin_mm"])
    axes = np.array([plane["axis_x"], plane["axis_down"]])
    width = plane["side_width_mm"]
    heights = np.array([.18, .50, .82]) * plane["side_height_mm"]
    # First two points in each row are the ends of the central 20 mm segment;
    # the rest are the 3 mm grid used to estimate local strain over a 20 mm window.
    grid_x = np.arange(5., width - 3., 3.)
    x = np.r_[width / 2 - 10, width / 2 + 10, grid_x]
    xx, yy = np.meshgrid(x, heights)
    board = np.column_stack((xx.ravel(), yy.ravel()))
    world = origin + board @ axes
    if not np.allclose(frozen_plane_x(world, *frozen, frozen, origin, axes), board[:, 0],
                       rtol=0, atol=1e-7):
        raise ValueError("Frozen reference does not recover its own physical ruler")

    endpoints = []
    for motion in ("rotation_only", "translation_only", "full_pose"):
        state_x = {}
        for state in STATES:
            samples = []
            for measured_rotation, measured_centre in groups[state]:
                rotation = frozen[0] if motion == "translation_only" else measured_rotation
                centre = frozen[1] if motion == "rotation_only" else measured_centre
                samples.append(frozen_plane_x(world, rotation, centre, frozen, origin, axes))
            state_x[state] = np.mean(samples, axis=0).reshape(len(LAYERS), len(x))
        lengths = [state_x[state][:, 1] - state_x[state][:, 0] for state in STATES]
        for layer, before, after in zip(LAYERS, *lengths):
            endpoints.append((motion, layer, 20., before, after, 100 * (after / before - 1)))
        if motion == "full_pose":
            grid_before = state_x["unloaded"][:, 2:]
            grid_displacement = state_x["loaded"][:, 2:] - grid_before
    write_csv("right_view_pose_cases.csv", ["motion_retained", "layer", "physical_gauge_mm",
              "apparent_unloaded_x_mm", "apparent_loaded_x_mm", "apparent_strain_percent"], endpoints)

    dic = next(row for row in read_csv(WATER / "motion_control/metal_only_comparison.csv")
               if row["view"] == "right")
    central = (grid_x / width >= .45) & (grid_x / width <= .55)
    comparisons = []
    for layer, field, before, dx in zip(LAYERS, ("top", "middle", "bottom"), grid_before, grid_displacement):
        slopes = []
        for centre_x in before[central]:
            in_gauge = np.abs(before - centre_x) <= 10
            slopes.append(np.polyfit(before[in_gauge], dx[in_gauge], 1)[0])
        prediction = 100 * np.median(slopes)
        on, off, delta = [float(dic[f"center_eps_{field}_{suffix}"]) for suffix in
                          ("compensated_pct", "uncompensated_pct", "delta_pp")]
        comparisons.append((layer, on, off, delta, prediction, delta - prediction))
    write_csv("strain_check.csv", ["layer", "dic_on_pct", "dic_off_pct", "dic_off_minus_on_pp",
              "static_plane_prediction_pct", "dic_delta_minus_prediction_pp"], comparisons)


if __name__ == "__main__":
    main()
