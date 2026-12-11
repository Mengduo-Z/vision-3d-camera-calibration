"""Export CAD-frame poses and six fixed tags at the measured black-border scale."""
import csv
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


def export():
    model = json.loads((HERE / "zero_6tag_poses_cad.json").read_text(encoding="utf-8"))
    scale = model["scale_verification"]["measured_tag_size_mm"] / 30.0
    with (HERE / "camera_poses_cad_30p00mm.csv").open(newline="") as source, (
        HERE / "camera_poses_cad_28p70mm.csv"
    ).open("w", newline="") as output:
        rows = csv.DictReader(source)
        writer = csv.DictWriter(output, fieldnames=rows.fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            center = [float(row[key]) * scale for key in ("Cx_mm", "Cy_mm", "Cz_mm")]
            for key, value in zip(("Cx_mm", "Cy_mm", "Cz_mm"), center):
                row[key] = round(value, 5)
            for key in ("tvec_x_mm", "tvec_y_mm", "tvec_z_mm"):
                row[key] = round(float(row[key]) * scale, 6)
            # The CAD drawing uses a fixed specimen mid-span datum at Z = 59 mm.
            row["dist_to_midspan_mm"] = round(math.dist(center, (0, 0, 59)), 4)
            writer.writerow(row)

    tags = model["reliable_tags_cad_30p00mm"]
    with (HERE / "tag_map_cad_28p70mm.csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        corners = [f"c{i}_{axis}" for i in range(4) for axis in "xyz"]
        writer.writerow(["tag_id", "plane", "cx_mm", "cy_mm", "cz_mm", *corners])
        for tag_id in sorted(tags, key=int):
            tag = tags[tag_id]
            points = [tag["center_cad_mm"], *tag["corners_cad_mm"]]
            writer.writerow([tag_id, tag["plane"], *(round(v * scale, 5) for p in points for v in p)])


if __name__ == "__main__":
    export()
