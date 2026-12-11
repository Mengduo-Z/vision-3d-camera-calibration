"""Compare per-frame pose correction against one frozen camera pose on identical zero-load frames."""
import argparse
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import cv2 as cv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RUN = HERE.parent
sys.path.insert(0, str(RUN / "dic"))
from zero_dic import SCALE, grid_points, measure


def read_table(path):
    with path.open(newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))


def save_table(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("" if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v)
                             for key, v in row.items()})


def matlab_string(path):
    return "'" + str(path.resolve()).replace("'", "''") + "'"


def group_images(folder, rows):
    images = []
    for row in rows:
        image = cv.imread(str(folder / row["image"]), cv.IMREAD_GRAYSCALE)
        if image is None:
            raise FileNotFoundError(folder / row["image"])
        images.append(image)
    return np.rint(np.mean(images, axis=0)).astype(np.uint8)


def pairings(rows):
    groups = {}
    for row in rows:
        groups.setdefault(int(row["group"]), []).append(row)
    if sorted(groups) != list(range(1, 8)) or any(len(members) != 4 for members in groups.values()):
        raise ValueError("Expected seven consecutive four-frame groups")
    front = groups[1]
    for number, group in sorted(groups.items()):
        if number == 1:
            yield number, group[0]["view"], front[:2], front[2:]
        else:
            yield number, group[0]["view"], front, group


def predicted_frozen_centers(poses, points, plane, pitch, origin):
    # A stationary material point has the same world location in all frames.
    # Its distorted pixel under the actual pose, when unprojected through a
    # frozen copy of the same intrinsic model, has the original camera ray.
    xy = origin + points * pitch
    normal = np.r_[-plane[:2], 1]
    world = np.column_stack((xy, xy @ plane[:2] + plane[2]))
    result = {}
    for i, row in enumerate(poses):
        rotation = np.array([float(row[f"R{r}{c}"]) for r in range(1,4) for c in range(1,4)]).reshape(3,3)
        translation = np.array([float(row[k]) for k in ("tx","ty","tz")])
        if i == 0:
            fixed_rotation = rotation
            center = -rotation.T @ translation
        rays = (world @ rotation.T + translation) @ fixed_rotation
        distance = (plane[2] - center @ normal) / (rays @ normal)
        result[row["filename"]] = (center + distance[:, None] * rays)[:, :2]
    if not np.allclose(result[poses[0]["filename"]], xy, atol=1e-6):
        raise ValueError("Frozen reference ray projection does not close")
    return result


def coverage(summary, fractions):
    # Define sufficient coverage before comparing the metrics. The accepted
    # nodes must span the material rather than cluster in a single corner.
    f = fractions[::3]
    bands = [(0.05, 0.15), (0.45, 0.55), (0.85, 0.95)]
    minimum = [max(2, int(np.ceil(((f >= lo) & (f <= hi)).sum() / 2))) for lo, hi in bands]
    counts = [summary["band_columns_" + label] for label in ("left", "center", "right")]
    enough = summary["n_valid"] >= np.ceil(.8 * summary["n_nodes"]) and all(
        count >= need for count, need in zip(counts, minimum))
    enough_strain = enough and summary["n_exx"] >= np.ceil(.75 * summary["n_nodes"])
    return bool(enough), bool(enough_strain), counts


def plot_results(results):
    fig, axes = plt.subplots(2, 1, figsize=(9.2, 6), sharex=True, layout="constrained")
    labels = [r["view"].replace("_", "\n") for r in results[::2]]
    x = np.arange(len(labels))
    for mode, color, dx in (("on", "#157770", -.17), ("off", "#ce6035", .17)):
        rows = [r for r in results if r["compensation"] == mode]
        pct = [100 * r["n_valid"] / r["n_nodes"] for r in rows]
        axes[0].bar(x + dx, pct, .32, color=color, label=f"Compensation {mode.upper()}")
        values = [r["vector_rms_mm"] for r in rows]
        axes[1].plot(x+dx, values, "o", color=color, markersize=6)
        for pos, value in zip(x+dx, values):
            if not np.isfinite(value):
                axes[1].annotate("×", (pos, .045), xycoords=("data","axes fraction"),
                                 ha="center", color=color, fontsize=11)
    axes[0].set_ylabel("Accepted subsets (%)")
    axes[0].set_ylim(0, 110)
    axes[0].legend(ncol=2, loc="upper center", bbox_to_anchor=(.5, 1.24), frameon=False)
    axes[1].set_ylabel("Spurious displacement\nvector RMS (mm)")
    axes[1].set_ylim(bottom=0)
    axes[1].set_xticks(x, labels)
    axes[1].set_xlabel("G1 uses disjoint frame halves.  × = insufficient coverage for a full-field result.")
    for ax in axes:
        ax.grid(axis="y", alpha=.2)
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE / "coverage_and_drift.png", dpi=180)
    plt.close(fig)


def compare(frozen):
    normal = RUN / "rectified"
    manifest = read_table(normal / "manifest.csv")
    frozen_rows = read_table(frozen / "manifest.csv")
    if [r["filename"] for r in manifest] != [r["filename"] for r in frozen_rows]:
        raise ValueError("ON and OFF frames differ or were reordered")
    first = [manifest[0]]
    if not np.array_equal(group_images(frozen, first), group_images(normal, first)):
        raise ValueError("Reference projections differ; resample both modes using the same MATLAB routine")
    roi = np.loadtxt(RUN / "dic/face_roi.csv", delimiter=",", skiprows=1)
    points = grid_points(roi)
    fractions = (points[:,0] - roi[0,0]) / (roi[-1,0] - roi[0,0])
    grid = json.loads((normal / "grid.json").read_text(encoding="utf-8-sig"))
    frozen_grid = json.loads((frozen / "grid.json").read_text(encoding="utf-8-sig"))
    dimensions = ("width_px", "height_px")
    metric_keys = ("mm_per_pixel", "x_at_col1_mm", "y_at_row1_mm", "tag_black_edge_mm")
    if (any(grid[key] != frozen_grid[key] for key in dimensions)
            or not np.allclose([grid[key] for key in metric_keys], [frozen_grid[key] for key in metric_keys])
            or not np.isclose(grid["mm_per_pixel"], SCALE)):
        raise ValueError("Check ON/OFF grid and DIC scales")
    pitch = grid["mm_per_pixel"]
    plane = np.array(json.loads((RUN / "pose/plane.json").read_text(encoding="utf-8-sig"))["a_b_c"])
    poses = read_table(RUN / "pose/camera_poses.csv")
    centers = predicted_frozen_centers(poses, points, plane, pitch,
                                      [grid["x_at_col1_mm"], grid["y_at_row1_mm"]])
    results, model_check = [], []
    for number, view, ref, tgt in pairings(manifest):
        src_name = "G1_first_two" if number == 1 else "G1_all_four"
        dst_name = "G1_last_two" if number == 1 else f"G{number}_all_four"
        for mode, directory in (("on", normal), ("off", frozen)):
            stats, _ = measure(group_images(directory, ref), group_images(directory, tgt), points, fractions)
            valid, strain_valid, counts = coverage(stats, fractions)
            results.append(dict(group=number, view=view, reference=src_name, target=dst_name, compensation=mode,
                                n_nodes=stats["n_nodes"], n_valid=stats["n_valid"], n_exx=stats["n_exx"],
                                valid_columns_left=counts[0], valid_columns_center=counts[1], valid_columns_right=counts[2],
                                displacement_coverage_pass=int(valid), strain_coverage_pass=int(strain_valid),
                                vector_rms_mm=stats["vector_rms_mm"] if valid else np.nan,
                                mean_u_mm=stats["u_mean_mm"] if valid else np.nan,
                                mean_v_mm=stats["v_mean_mm"] if valid else np.nan,
                                center_bend_mm=stats["center_bend_mm"] if valid else np.nan,
                                apparent_exx_rms_pct=stats["exx_rms_pct"] if strain_valid else np.nan))
        delta = np.mean([centers[r["filename"]] for r in tgt], axis=0) - np.mean(
            [centers[r["filename"]] for r in ref], axis=0)
        search_half_mm = 76 * pitch
        predicted_in_search = np.all(np.abs(delta) <= search_half_mm, axis=1)
        model_check.append(dict(group=number, view=view, reference=src_name, target=dst_name,
                                n_nodes=len(delta), search_half_width_mm=search_half_mm,
                                predicted_nodes_in_translation_search=int(predicted_in_search.sum()),
                                predicted_vector_rms_mm=np.sqrt(np.mean(np.sum(delta**2, axis=1))),
                                predicted_mean_u_mm=delta[:,0].mean(), predicted_mean_v_mm=delta[:,1].mean()))
    save_table("compensation_comparison.csv", results)
    save_table("frozen_pose_prediction.csv", model_check)
    plot_results(results)
    for row in results:
        print(row["view"], row["compensation"], row["n_valid"], row["vector_rms_mm"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photos", type=Path, default=RUN.parent/"photo_zero")
    parser.add_argument("--frozen-dir", type=Path, help="Reuse a frozen run_zero_rectification output directory")
    parser.add_argument("--matlab", default="matlab")
    args = parser.parse_args()
    cv.setNumThreads(3)
    if args.frozen_dir:
        compare(args.frozen_dir)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            code = (f"addpath({matlab_string(RUN)}); "
                    f"run_zero_rectification({matlab_string(args.photos)}, {matlab_string(folder)}, true)")
            subprocess.run([args.matlab, "-batch", code], check=True)
            compare(folder)
