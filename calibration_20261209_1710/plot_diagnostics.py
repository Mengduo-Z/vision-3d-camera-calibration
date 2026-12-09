"""Plot the measured camera calibration in its original JPEG coordinate system."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects
from matplotlib.ticker import MaxNLocator
import cv2 as cv
import numpy as np
from PIL import Image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("photos", type=Path)
    parser.add_argument("--results", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    font = Path("C:/Windows/Fonts/msyh.ttc")
    if font.exists():
        font_manager.fontManager.addfont(font)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=font).get_name()
    plt.rcParams.update({"axes.unicode_minus": False, "font.size": 11, "axes.edgecolor": "#96a4ad",
                         "axes.labelcolor": "#283d48", "xtick.color": "#435864", "ytick.color": "#435864"})
    data = json.loads((args.results / "calibration.json").read_text(encoding="utf-8-sig"))
    with (args.results / "corners.csv").open(newline="", encoding="utf-8-sig") as src:
        rows = list(csv.DictReader(src))
    views = data["views"]
    width, height = data["image_size_wh"]
    first = views[0]["filename"]
    corners = {(int(r["col_0"]), int(r["row_0"])): (float(r["u_px_0"]), float(r["v_px_0"]))
               for r in rows if r["file"] == first}
    all_points = np.array([(float(r["u_px_0"]), float(r["v_px_0"])) for r in rows])

    fig = plt.figure(figsize=(12.5, 9.4), dpi=144, facecolor="white")
    fig.text(0.072, 0.957, "棋盘标定  /  2026-12-09", fontsize=24, color="#183541", va="top", weight="bold")
    fig.text(0.073, 0.909, f"MF {data['focus_MF_user_setting']:.2f}   ·   {width} × {height} px"
             f"   ·   {len(views)} 张照片   ·   棋盘点间距 {data['square_mm']:g} mm",
             fontsize=12, color="#455e6b", va="top")
    spec = fig.add_gridspec(2, 2, left=.075, right=.965, top=.826, bottom=.098,
                            height_ratios=(1.24, .83), wspace=.23, hspace=.45)
    view = fig.add_subplot(spec[0, 0])
    with Image.open(args.photos / first) as original:
        preview = original.copy()
        preview.thumbnail((1080, 1080))
    bounds = (-0.5, width - .5, height - .5, -.5)
    view.imshow(preview, extent=bounds, interpolation="bilinear")
    sample_points = np.array(list(corners.values()))
    view.scatter(*sample_points.T, s=12, facecolors="#ffdb61", edgecolors="#1f2c33", linewidths=.38)
    origin = np.array(corners[0, 0])
    view.scatter(*origin, s=45, c="white", edgecolors="#1a2630", zorder=5)
    halo = [patheffects.withStroke(linewidth=2.7, foreground="#192933")]
    for dest, letter, color, text_offset in [
        (corners[3, 0], "X", "#ffba62", (9, -1)), (corners[0, 3], "Y", "#8cebd9", (-4, -15))]:
        view.annotate("", xy=dest, xytext=origin,
                      arrowprops=dict(arrowstyle="-|>", color=color, lw=2.7,
                                      mutation_scale=14, path_effects=halo, shrinkA=2, shrinkB=0))
        view.annotate(letter, xy=dest, xytext=text_offset, textcoords="offset points", color=color,
                      weight="bold", size=13, path_effects=halo)
    view.annotate("O", origin, xytext=(-16, 5), textcoords="offset points", color="white",
                  fontsize=13, weight="bold", path_effects=halo)
    view.set(xlim=bounds[:2], ylim=bounds[2:], xticks=[], yticks=[])
    view.set_title("棋盘坐标系", loc="left", fontsize=15, color="#183541", pad=10)
    view.set_xlabel(first, fontsize=10)

    cov = fig.add_subplot(spec[0, 1])
    hull = cv.convexHull(all_points.astype(np.float32)).reshape(-1, 2)
    cov.fill(*hull.T, facecolor="#e8f4f3", edgecolor="#67a6a8", linewidth=.8)
    cov.scatter(*all_points.T, s=4, c="#156e83", alpha=.52, linewidths=0)
    pp = np.asarray(data["K"])[:2, 2]
    cov.scatter(*pp, marker="+", s=140, linewidths=1.9, color="#bb4b23", label="估计主点")
    cov.legend(loc="upper right", fontsize=9, framealpha=.93)
    cov.set(title="", xlim=(0, width - 1), ylim=(height - 1, 0), aspect="equal")
    cov.set_xlabel("图像横坐标 u（px）", fontsize=10, labelpad=2)
    cov.set_ylabel("图像纵坐标 v（px）", fontsize=10, labelpad=3)
    cov.set_xticks(np.arange(0, width, 1000))
    cov.set_yticks(np.arange(0, height, 1000))
    cov.tick_params(labelsize=9)
    cov.set_title(f"角点凸包覆盖 {data['corner_hull_area_fraction']:.1%} 的画面",
                  loc="left", fontsize=15, color="#183541", pad=10)

    err = fig.add_subplot(spec[1, :])
    idx = np.arange(1, len(views) + 1)
    validation = data["validation"]["models"][data["model"]]
    for line, color, label, marker in [
        ([v["rms_px"] for v in views], "#11667d", "参与标定时", "o"),
        (validation["per_view_rms_px"], "#b4581a", "分组留出验证", "D")]:
        err.plot(idx, line, color=color, marker=marker, markersize=3.8, lw=1.3, label=label)
    err.set_axisbelow(True)
    err.grid(axis="y", color="#dce4e8", lw=.9)
    err.spines[["top", "right"]].set_visible(False)
    err.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    err.set_xlim(.5, len(views) + .5)
    err.set_ylim(bottom=0)
    ticks = sorted({1, *range(5, len(views)+1, 5), len(views)})
    err.set_xticks(ticks)
    err.set_xlabel("照片序号（按文件名排序，从 1 开始）", fontsize=11)
    err.set_ylabel("重投影 RMS（px）", fontsize=11)
    err.set_title("每张照片的角点重投影误差", loc="left", fontsize=15, color="#183541", pad=11)
    err.legend(loc="lower right", bbox_to_anchor=(1, 1.005), ncol=2, frameon=False, fontsize=10)
    fig.savefig(args.results / "diagnostics.png", dpi=144, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
