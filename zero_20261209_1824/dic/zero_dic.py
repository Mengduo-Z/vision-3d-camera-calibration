"""Measure zero drift on the speckled face after perspective compensation."""
import csv
import json
import sys
from pathlib import Path

import cv2 as cv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RECT = HERE.parent / "rectified"
sys.path.insert(0, str(HERE.parents[1] / "water_20261209_17" / "dic"))
from analyze import SCALE, correlate, grid_points


def mean_image(images):
    return np.rint(np.mean(images, axis=0)).astype(np.uint8)


def rms(values):
    return float(np.sqrt(np.mean(np.asarray(values)**2))) if len(values) else np.nan


def percentile_abs(values, percent=95):
    return float(np.percentile(np.abs(values), percent)) if len(values) else np.nan


def axial_strain(u, points, good):
    # Same horizontal material-coordinate gauge as the bottle experiment.
    result = np.full(len(points), np.nan)
    layers = np.arange(len(points)) % 3
    for i in np.flatnonzero(good):
        dx_px = points[:, 0] - points[i, 0]
        use = good & (layers == layers[i]) & (np.abs(dx_px) <= 80)
        if use.sum() >= 5 and dx_px[use].min() < 0 < dx_px[use].max() and np.ptp(dx_px[use]) >= 120:
            result[i] = 100 * np.polyfit(dx_px[use] * SCALE, u[use], 1)[0]
    return result


def bend_metrics(v, frac):
    # At least two of the three layers must be valid in each column.
    columns = v.reshape(-1, 3)
    usable = np.isfinite(columns).sum(axis=1) >= 2
    ordinate = np.full(len(columns), np.nan)
    if usable.any():
        ordinate[usable] = np.nanmedian(columns[usable], axis=1)
    pos = frac[::3]
    left, center, right = [(pos >= lo) & (pos <= hi) & usable
                           for lo, hi in [(0.05, 0.15), (0.45, 0.55), (0.85, 0.95)]]
    bend = np.nan
    if min(left.sum(), center.sum(), right.sum()) >= 2:
        line = np.interp(pos[center], [np.median(pos[left]), np.median(pos[right])],
                         [np.median(ordinate[left]), np.median(ordinate[right])])
        bend = float(np.median(ordinate[center] - line))
    return dict(band_columns_left=int(left.sum()), band_columns_center=int(center.sum()),
                band_columns_right=int(right.sum()), center_bend_mm=bend)


def measure(a, b, points, frac):
    uv, corr, gap, closure, good = correlate(a, b, points)
    displacement = np.where(good[:, None], uv * SCALE, np.nan)
    u, v = displacement.T
    vector = np.hypot(u[good], v[good])
    strain = axial_strain(u, points, good)
    e = strain[np.isfinite(strain)]
    summary = dict(n_nodes=len(points), n_valid=int(good.sum()), n_exx=len(e),
                   u_mean_mm=float(u[good].mean()) if good.any() else np.nan,
                   v_mean_mm=float(v[good].mean()) if good.any() else np.nan,
                   u_rms_mm=rms(u[good]), v_rms_mm=rms(v[good]),
                   vector_rms_mm=rms(vector), vector_p95_mm=percentile_abs(vector),
                   exx_mean_pct=float(e.mean()) if len(e) else np.nan,
                   exx_rms_pct=rms(e), exx_abs_p95_pct=percentile_abs(e),
                   median_zncc=float(np.median(corr[good])) if good.any() else np.nan,
                   **bend_metrics(v, frac))
    fields = dict(accepted=good, u_mm=u, v_mm=v, apparent_exx_pct=strain,
                  zncc=corr, peak_gap=gap, roundtrip_px=closure)
    return summary, fields


def write_rows(filename, rows):
    with (HERE / filename).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_groups():
    grid = json.loads((RECT / "grid.json").read_text(encoding="utf-8-sig"))
    if not np.isclose(grid["mm_per_pixel"], SCALE):
        raise ValueError("Check scale against ROI, subset size and strain gauge.")
    with (RECT / "manifest.csv").open(newline="", encoding="utf-8-sig") as file:
        manifest = list(csv.DictReader(file))
    groups = {}
    for row in sorted(manifest, key=lambda r: r["filename"]):
        key = int(row["group"])
        frame = cv.imread(str(RECT / row["image"]), cv.IMREAD_GRAYSCALE)
        if frame is None:
            raise FileNotFoundError(RECT / row["image"])
        if key not in groups:
            groups[key] = dict(view=row["view"], names=[], images=[])
        groups[key]["names"].append(row["filename"])
        groups[key]["images"].append(frame)
    if sorted(groups) != list(range(1,8)) or any(len(g["names"]) != 4 for g in groups.values()):
        raise ValueError("Expected seven consecutive groups of four frames")
    return groups


def diagnostics(roi, points, reference, group_rows, split_rows):
    fig, ax = plt.subplots(figsize=(11, 2.4), layout="constrained")
    ax.imshow(reference, cmap="gray", vmin=0, vmax=255)
    for j, (name, color) in enumerate([("Upper", "#0582a5"), ("Middle", "#ef9f31"), ("Lower", "#bc5377")]):
        ax.scatter(*points[j::3].T, s=5, c=color, label=name)
    for edge in (1, 2):
        ax.plot(roi[:,0], roi[:,edge], lw=1, c="#58bc8a")
    ax.set(xlim=(roi[0,0]-25, roi[-1,0]+25), ylim=(roi[:,2].max()+35, roi[:,1].min()-25))
    ax.set_axis_off()
    ax.legend(ncols=3, loc="upper right", fontsize=8)
    fig.savefig(HERE / "reference_subsets.png", dpi=155)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(9.2, 6), sharex=True, layout="constrained")
    x = np.arange(len(group_rows))
    for ax, metric, ylabel in zip(axes, ["vector_rms_mm", "exx_rms_pct"],
                                  ["Displacement RMS (mm)", "Axial strain RMS (%)"]):
        cross = [r[metric] for r in group_rows[1:]]
        ax.bar(x[1:], cross, width=.63, color="#246b82", label="Group mean vs frontal reference")
        ax.scatter(x, [r[metric] for r in split_rows], s=40, marker="D", color="#ce7524",
                   label="First vs last two images at same pose", zorder=3)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].legend(frameon=False, loc="upper left", fontsize=8)
    axes[1].set_xticks(x, [f"G{r['group']}\n{r['view'].replace('_',' ')}" for r in group_rows], fontsize=8)
    axes[0].set_title("Unloaded face after perspective compensation", loc="left")
    fig.savefig(HERE / "zero_drift.png", dpi=175)
    plt.close(fig)


def residual_maps(group_rows, cross_fields, frac):
    fig, axes = plt.subplots(len(cross_fields), 3, figsize=(11,6), sharex=True, sharey=True,
                             layout="constrained")
    keys = ["u_mm","v_mm","apparent_exx_pct"]
    labels = ["Horizontal drift (mm)", "Vertical drift (mm)", "Axial strain (%)"]
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#dfdfdf")
    pos = frac[::3]*100
    bounds = (pos[0]-(pos[1]-pos[0])/2, pos[-1]+(pos[-1]-pos[-2])/2, 3.5, .5)
    for j,(key,label) in enumerate(zip(keys,labels)):
        limit = max(np.nanmax(np.abs(f[key])) for f in cross_fields)
        for i,(r,f) in enumerate(zip(group_rows[1:],cross_fields)):
            ax = axes[i,j]
            mat = f[key].reshape(-1,3).T
            image = ax.imshow(mat, aspect="auto", interpolation="nearest", extent=bounds,
                              cmap=cmap, vmin=-limit, vmax=limit)
            ax.set_yticks([1,2,3], ["U","M","L"], fontsize=6)
            if j == 0:
                ax.set_ylabel(f"G{r['group']}", rotation=0, labelpad=12, fontsize=9)
            if i == 0:
                ax.set_title(label, fontsize=10)
        axes[-1,j].set_xlabel("Position along face (%)", fontsize=9)
        fig.colorbar(image, ax=axes[:,j].tolist(), location="bottom", shrink=.82, aspect=32)
    fig.suptitle("Signed zero-load residuals on the three measured rows", fontsize=13)
    fig.savefig(HERE / "residual_maps.png", dpi=170)
    plt.close(fig)


def main():
    cv.setNumThreads(3)
    groups = load_groups()
    roi = np.loadtxt(HERE / "face_roi.csv", delimiter=",", skiprows=1)
    points = grid_points(roi)
    frac = (points[:, 0] - roi[0, 0]) / (roi[-1, 0] - roi[0, 0])
    write_rows("sample_points.csv", [dict(node=i+1, layer=i%3+1, length_fraction=frac[i],
                                          x_px=p[0], y_px=p[1]) for i,p in enumerate(points)])
    ref = groups[1]["images"]
    reference = mean_image(ref)
    main_rows, split_rows, frame_rows, field_rows = [], [], [], []
    cross_fields = []
    for group in sorted(groups):
        data = groups[group]
        frames = data["images"]
        keys = dict(group=group, view=data["view"])
        split, split_field = measure(mean_image(frames[:2]), mean_image(frames[2:]), points, frac)
        split_rows.append(dict(**keys, **split))
        if group == 1:
            # A reference compared with itself would report an artificial zero.
            main_rows.append(dict(**keys, comparison="first_two_vs_last_two", **split))
            field = split_field
        else:
            cross, field = measure(reference, mean_image(frames), points, frac)
            main_rows.append(dict(**keys, comparison="group_mean_vs_G1_mean", **cross))
            cross_fields.append(field)
        for i, pt in enumerate(points):
            field_rows.append(dict(**keys, node=i+1, layer=i%3+1, length_fraction=frac[i],
                                   x_px=pt[0], y_px=pt[1], **{k: a[i] for k, a in field.items()}))
        for i, frame in enumerate(frames):
            # Front frames are tested against the other three front frames.
            base = mean_image(ref[:i]+ref[i+1:]) if group == 1 else reference
            summary, _ = measure(base, frame, points, frac)
            frame_rows.append(dict(**keys, target=data["names"][i],
                                   reference="G1_other_three" if group==1 else "G1_all_four", **summary))

    common = np.logical_and.reduce([f["accepted"] for f in cross_fields])
    common_e = np.logical_and.reduce([np.isfinite(f["apparent_exx_pct"]) for f in cross_fields])
    for row, field in zip(main_rows[1:], cross_fields):
        row["n_common"] = int(common.sum())
        row["common_vector_rms_mm"] = rms(np.hypot(field["u_mm"][common], field["v_mm"][common]))
        row["n_common_exx"] = int(common_e.sum())
        row["common_exx_rms_pct"] = rms(field["apparent_exx_pct"][common_e])
    for key in ("n_common", "common_vector_rms_mm", "n_common_exx", "common_exx_rms_pct"):
        main_rows[0][key] = ""
    write_rows("group_summary.csv", main_rows)
    write_rows("same_pose_split.csv", split_rows)
    write_rows("frame_summary.csv", frame_rows)
    write_rows("group_fields.csv", field_rows)
    diagnostics(roi, points, reference, main_rows, split_rows)
    residual_maps(main_rows, cross_fields, frac)
    for row in main_rows:
        print(row["group"], row["view"], row["n_valid"], row["n_exx"],
              row["vector_rms_mm"], row["exx_rms_pct"], row["center_bend_mm"], flush=True)


if __name__ == "__main__":
    main()
