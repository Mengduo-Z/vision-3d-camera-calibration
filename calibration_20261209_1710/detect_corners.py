"""Extract and verify the 9 by 6 checkerboard from the unrotated JPEG raster."""
import argparse
import csv
from pathlib import Path

import cv2 as cv
import numpy as np


COLS, ROWS = 9, 6
QUADRANTS = np.float32([[-1, -1], [1, -1], [1, 1], [-1, 1]])
CRITERIA = (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_MAX_ITER, 80, 0.001)


def candidate_lattices(small):
    for flags in (0, cv.CALIB_CB_NORMALIZE_IMAGE):
        ok, points = cv.findChessboardCornersSB(small, (COLS, ROWS), flags=flags)
        if ok:
            yield points.reshape(ROWS, COLS, 2)
    ok, points = cv.findChessboardCorners(small, (COLS, ROWS))
    if ok:
        yield points.reshape(ROWS, COLS, 2)
    # SB can extend a smaller seed through partly cropped border squares.
    # Some extensions include a screen-edge row. Check every possible 9x6
    # crop with all 54 optical saddle tests before accepting any of them.
    ok, points, meta = cv.findChessboardCornersSBWithMeta(small, (4, 4), flags=cv.CALIB_CB_LARGER)
    if ok:
        lattice = points.reshape(*meta.shape, 2)
        if abs(np.diff(lattice, axis=1)[..., 1].mean()) > abs(np.diff(lattice, axis=1)[..., 0].mean()):
            lattice = lattice.transpose(1, 0, 2)
        for r in range(lattice.shape[0] - ROWS + 1):
            for c in range(lattice.shape[1] - COLS + 1):
                yield lattice[r:r+ROWS, c:c+COLS]


def orient(lattice):
    if np.diff(lattice, axis=1)[..., 0].mean() < 0:
        lattice = lattice[:, ::-1]
    if np.diff(lattice, axis=0)[..., 1].mean() < 0:
        lattice = lattice[::-1, :]
    return np.ascontiguousarray(lattice)


def has_expected_saddles(small, grid):
    # Both white quadrants must be brighter than both black quadrants.
    # In the upper left inner junction NW and SE are black; polarity
    # alternates on each step in either direction.
    basis_x, basis_y = np.gradient(grid, axis=1), np.gradient(grid, axis=0)
    extent = np.array(small.shape[::-1]) - 2
    for row, col in np.ndindex(ROWS, COLS):
        point = grid[row, col]
        directions = QUADRANTS @ np.stack((basis_x[row, col], basis_y[row, col]))
        for radius in (0.17, 0.10, 0.055, 0.032):
            sample = point + radius * directions
            if (sample >= 1).all() and (sample < extent).all():
                break
        else:
            return False
        levels = np.array([cv.getRectSubPix(small, (3, 3), tuple(p)).mean() for p in sample])
        black, white = (levels[::2], levels[1::2]) if (row+col) % 2 == 0 else (levels[1::2], levels[::2])
        if white.min() - black.max() < max(30.0, 0.45 * np.ptp(levels)):
            return False
    return True


def observations(path):
    jpeg = np.fromfile(path, np.uint8)
    small = cv.imdecode(jpeg, cv.IMREAD_REDUCED_GRAYSCALE_8 | cv.IMREAD_IGNORE_ORIENTATION)
    for proposal in candidate_lattices(small):
        grid = orient(proposal)
        if has_expected_saddles(small, grid):
            break
    else:
        raise ValueError(f"{path.name}: could not verify all 54 interior intersections")

    full = cv.imdecode(jpeg, cv.IMREAD_GRAYSCALE | cv.IMREAD_IGNORE_ORIENTATION)
    if not np.array_equal(np.array(small.shape)*8, full.shape):
        raise ValueError(f"{path.name}: unexpected reduced JPEG size")
    # The 1/8-scale JPEG decoder samples 8x8 blocks. Transfer the centers to
    # the native raster. The broad window spans the softened transitions in
    # this set; reduce it where an intersection is close to the raster edge.
    seeds = (grid.reshape(-1, 2) + 0.5) * 8.0 - 0.5
    clearance = np.minimum(seeds, np.array(full.shape[::-1]) - 1 - seeds).min(axis=1)
    windows = np.minimum(90, np.floor(clearance).astype(int) - 14)
    if windows.min() < 12:
        raise ValueError(f"{path.name}: corner too close to raster edge")
    hits = seeds.copy()
    for half_width in np.unique(windows):
        use = windows == half_width
        points = seeds[use].reshape(-1, 1, 2).copy()
        win = (int(half_width), int(half_width))
        cv.cornerSubPix(full, points, win, (-1, -1), CRITERIA)
        hits[use] = points[:, 0]
    if not has_expected_saddles(small, ((hits + 0.5) / 8 - 0.5).reshape(ROWS, COLS, 2)):
        raise ValueError(f"{path.name}: native refinement failed the saddle test")
    return hits.reshape(ROWS, COLS, 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("photos", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("observations.csv"))
    args = parser.parse_args()
    paths = sorted(p for p in args.photos.iterdir() if p.suffix.lower() in (".jpg", ".jpeg"))
    if not paths:
        parser.error("No JPEG images in the supplied directory")
    rows = []
    for path in paths:
        hits = observations(path)
        rows.extend((path.name, col, row, *hits[row, col]) for row, col in np.ndindex(ROWS, COLS))
        print(path.name, ROWS * COLS, "verified", flush=True)
    with args.out.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["filename", "col", "row", "u_px", "v_px"])
        writer.writerows(rows)


if __name__ == "__main__":
    cv.setNumThreads(3)
    main()
