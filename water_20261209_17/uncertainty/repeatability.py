"""Recompute the frontal DIC estimate from individual observations and subsets."""
import csv
import itertools
import sys
from pathlib import Path

import cv2 as cv
import numpy as np

HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
sys.path.insert(0, str(EXPERIMENT / "dic"))
import analyze as dic


def mean_image(entries):
    return np.rint(np.mean([image for _, image in entries], axis=0)).astype(np.uint8)


def load_front_images():
    groups = {"unloaded": [], "loaded": []}
    with (EXPERIMENT / "rectified" / "manifest.csv").open(newline="", encoding="utf-8-sig") as src:
        for row in csv.DictReader(src):
            if row["view"] == "front":
                image = cv.imread(str(EXPERIMENT / "rectified" / row["image"]), cv.IMREAD_GRAYSCALE)
                if image is None:
                    raise ValueError(f"Unable to read {row['image']}")
                groups[row["state"]].append((row["filename"], image))
    for entries in groups.values():
        if len(entries) != 4:
            raise ValueError("Expected 4 frames in each frontal state")
    return groups["unloaded"], groups["loaded"]


def main():
    cv.setNumThreads(2)
    unloaded, loaded = load_front_images()
    roi = np.loadtxt(EXPERIMENT / "dic" / "unloaded_face_roi.csv", delimiter=",", skiprows=1)
    points = dic.grid_points(roi)
    fraction = (points[:, 0] - roi[0, 0]) / (roi[-1, 0] - roi[0, 0])
    results = []

    def run(kind, reference, target, reference_points):
        summary = []
        next_points = dic.compare(kind, mean_image(reference), mean_image(target), reference_points,
                                  points, fraction, [], [], summary)
        row = summary[0]
        results.append({
            "comparison": kind,
            "reference_frames": "+".join(name for name, _ in reference),
            "target_frames": "+".join(name for name, _ in target),
            "subset_width_px": 2 * dic.RADIUS + 1,
            "accepted": row["accepted"],
            "total": row["total"],
            "center_bend_mm": row["center_bend_mm"],
        })
        return next_points

    loaded_points = run("all_frames", unloaded, loaded, points)
    published = EXPERIMENT / "dic" / "summary.csv"
    with published.open(newline="", encoding="utf-8-sig") as src:
        official = next(r for r in csv.DictReader(src) if r["comparison"] == "front_loaded_minus_front_unloaded")
    if not np.isclose(results[0]["center_bend_mm"], float(official["center_bend_mm"]), atol=1e-6, rtol=0):
        raise ValueError("The four-frame estimate differs from the published result")

    for ref, target in itertools.product(unloaded, loaded):
        run("single_pair", [ref], [target], points)
    for state, frames, centers in [("unloaded", unloaded, points), ("loaded", loaded, loaded_points)]:
        for ref, target in itertools.combinations(frames, 2):
            run(state + "_same_state", [ref], [target], centers)
        for i in range(len(frames)):
            retained = frames[:i] + frames[i+1:]
            ref, target = (retained, loaded) if state == "unloaded" else (unloaded, retained)
            run("omit_one_" + state, ref, target, points)

    # Keep the physical sampling positions and definition of deflection fixed.
    # A two-pixel radius increase still fits the original three-pixel margin.
    for radius in (20, 23, 28):
        dic.RADIUS = radius
        run("vary_subset_window", unloaded, loaded, points)
    path = HERE / "front_dic_repeatability.csv"
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for category in dict.fromkeys(r["comparison"] for r in results):
        subset = [r for r in results if r["comparison"] == category]
        values = [r["center_bend_mm"] for r in subset]
        print(category, len(values), min(values), max(values),
              "minimum accepted", min(r["accepted"] for r in subset), flush=True)


if __name__ == "__main__":
    main()
