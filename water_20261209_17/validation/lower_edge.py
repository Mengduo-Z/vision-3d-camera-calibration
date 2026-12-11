"""Check frontal bending by tracing the silhouette in each rectified image."""
import csv
import itertools
import json
import sys
from pathlib import Path

import cv2 as cv
import numpy as np


HERE = Path(__file__).resolve().parent
RECT = HERE.parent / "rectified"
sys.path.insert(0, str(HERE.parent))
from tag_scale import GRID_PITCH_MM

# Pixel coordinates on the fixed 2361 x 601 rectified grid. The endpoints establish
# the same span fractions as the face ROI used for material-point DIC.
LEFT, RIGHT = 104, 2184
XS = np.arange(LEFT + 40, RIGHT - 39, 4)
FRACTION = (XS - LEFT) / (RIGHT - LEFT)


def lower_edge(gray):
    # Track the bright foam-to-dark-background transition. The broad row
    # interval contains both the loaded and unloaded edges in all front views.
    # A continuous path suppresses bright/dark transitions around single dots.
    first, last = 238, 363
    im = cv.GaussianBlur(gray.astype(np.float32), (0, 0), sigmaX=5, sigmaY=1.5)
    strength = im[first-1:last, XS] - im[first+1:last+2, XS]
    transitions = np.array([-2, -1, 0, 1, 2])
    back = np.zeros_like(strength, dtype=np.int16)
    previous = strength[:, 0].copy()
    rows = np.arange(len(previous))
    for col in range(1, len(XS)):
        from_rows = rows[:, None] + transitions
        valid = (from_rows >= 0) & (from_rows < len(rows))
        score = previous[from_rows.clip(0, len(rows)-1)] - 3 * np.abs(transitions)
        score[~valid] = -np.inf
        best = np.argmax(score, axis=1)
        back[:, col] = from_rows[rows, best]
        previous = strength[:, col] + score[rows, best]
    path = np.zeros(len(XS), dtype=int)
    path[-1] = previous.argmax()
    for col in range(len(XS)-1, 0, -1):
        path[col-1] = back[path[col], col]
    if path.min() < 1 or path.max() >= len(rows)-1:
        raise ValueError("Selected contour touches the search boundary")
    # Subpixel maximum of the vertical edge response around the path.
    columns = np.arange(len(XS))
    lo, mid, hi = (strength[path+i, columns] for i in (-1, 0, 1))
    curvature = lo - 2*mid + hi
    delta = np.divide(0.5*(lo-hi), curvature, out=np.zeros_like(mid), where=curvature < -0.01)
    return first + path + np.clip(delta, -0.5, 0.5)


def displacement(a, b, scale):
    delta = (b-a)*scale
    left, center, right = [(FRACTION >= lo) & (FRACTION <= hi)
                           for lo, hi in [(0.05, 0.15), (0.45, 0.55), (0.85, 0.95)]]
    yl, yc, yr = (np.median(delta[band]) for band in (left, center, right))
    xl, xr = np.median(FRACTION[left]), np.median(FRACTION[right])
    chord = yl + (yr-yl)*(FRACTION[center]-xl)/(xr-xl)
    return [yl, yc, yr, np.median(delta[center]-chord)]


def main():
    grid = json.loads((RECT / "grid.json").read_text())
    scale = grid["mm_per_pixel"]
    if not np.isclose(scale, GRID_PITCH_MM) or (grid["width_px"], grid["height_px"]) != (2361, 601):
        raise ValueError("Check search window and span for this rectified grid")
    groups = {"unloaded": [], "loaded": []}
    with (RECT / "manifest.csv").open(newline="", encoding="utf-8-sig") as src:
        for row in sorted(csv.DictReader(src), key=lambda r: r["filename"]):
            if row["view"] == "front":
                gray = cv.imread(str(RECT / row["image"]), cv.IMREAD_GRAYSCALE)
                if gray is None:
                    raise FileNotFoundError(row["image"])
                groups[row["state"]].append((row["filename"], lower_edge(gray)))
    before, after = groups["unloaded"], groups["loaded"]
    if len(before) != 4 or len(after) != 4:
        raise ValueError("Expected 4 unloaded and 4 loaded frontal frames")

    def mean_edge(frames):
        return np.mean([edge for _, edge in frames], axis=0)

    results = []
    for label, a, b in [("all_4", before, after), ("first_2", before[:2], after[:2]),
                        ("last_2", before[2:], after[2:])]:
        results.append([label, "+".join(n for n, _ in a), "+".join(n for n, _ in b),
                        *displacement(mean_edge(a), mean_edge(b), scale)])
    for label, pairs in [("load_pair", itertools.product(before, after)),
                         ("unloaded_repeat", itertools.combinations(before, 2)),
                         ("loaded_repeat", itertools.combinations(after, 2))]:
        for (na, a), (nb, b) in pairs:
            results.append([label, na, nb, *displacement(a, b, scale)])
    with (HERE / "front_lower_edge.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["comparison", "reference", "target", "left_down_mm", "center_down_mm",
                         "right_down_mm", "center_bend_mm"])
        for row in results:
            writer.writerow([*row[:3], *[f"{v:.6f}" for v in row[3:]]])
    print(f"Mean frontal lower-edge deflection: {results[0][-1]:.4f} mm")


if __name__ == "__main__":
    main()
