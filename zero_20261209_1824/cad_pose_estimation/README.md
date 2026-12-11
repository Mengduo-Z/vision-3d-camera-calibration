# Zero-Drift Camera Pose Estimation in the CAD Rig Frame (`photo_zero/`)

3D camera position & orientation estimation for all **7 camera groups (`G1–G7`, 28 frames)** in `photo_zero/` (`zero_20261209_1824`), expressed directly in the **DIC rig CAD coordinate frame** (`cad_dic_rig/`) using the `8192 × 6144` calibration (`calibration_20261209_1710/calibration.json`) and the **6 reliable rig-mounted AprilTags (`ID 0, 2, 4, 6` vertical stands + `ID 3, 7` baseplate)** — excluding loose table tags `ID 1` and `ID 5`.

## Measured AprilTag side of 28.7 mm

The operator measured the black border at **28.7 mm**. The seven representative camera poses and six fixed tags use a length factor of **28.7 / 30** relative to the nominal reconstruction. G1 is at **(+7.5, −309.6, +61.7) mm** in the CAD frame. The camera directions and pixel reprojections follow from the same image observations. The CAD drawing supplies the fixed rig dimensions and the nominal mid-span reference at (0, 0, 59) mm. [Measured camera poses](camera_poses_cad_28p70mm.csv) · [Measured tag coordinates](tag_map_cad_28p70mm.csv)

Run `python zero_20261209_1824/cad_pose_estimation/export_measured_scale.py` from the repository root to regenerate both measured-scale tables from the nominal poses and tag geometry.

## Interactive 3D Viewer (Standalone HTML)

- **File:** [`zero_drift_cameras_3d.html`](zero_drift_cameras_3d.html) — 100% self-contained (zero external CDN dependencies; works offline in any browser).
- **Controls:** `Iso` / `Top (XY)` / `Side (YZ)` / `Behind Cam` presets, drag-to-orbit, scroll-to-zoom, and camera subset toggles. The scale selector opens at **28.70 mm measured** and also shows the earlier 28.93 mm image estimate and the 30.00 mm nominal size.

---

## CAD Rig Coordinate Frame Convention

The axes follow the [coordinate reference in the CAD generator](../../cad_dic_rig/p1s_truss_base_and_bars/generate_p1s_parts.py#L18).

- **Origin `(0, 0, 0)`:** Mid-span (`X = 0`), front speckled specimen face (`Y = 0`), baseplate top surface (`Z = 0`).
- **`+X`:** Right along the specimen span (M5-bolted roller cradles at `X = ±120 mm`; nominal `02-tag-stand` slots at `X = ±179 mm`).
- **`+Y`:** Into specimen depth, away from camera (`baseplate Y ∈ [-29.5, +179.5] mm`).
- **`+Z`:** Upward (`baseplate bottom Z = -11 mm`, `Ø16` roller centers `Z = +46 mm`, specimen `Z ∈ [+54, +64] mm`).
- **Projection convention (OpenCV):** `X_cam = R_cad_to_cam @ X_cad + tvec_cad`, camera optical center `C_cad = -R_cad_to_cam.T @ tvec_cad`.

---

## Earlier image-based check at 28.93 mm and 30.00 mm

Coplanar pixel-ratio measurement of the 4 vertical AprilTags (`ID 2, 4, 6, 0`) directly against the bare **`46.00 mm`** 3D-printed `02-tag-stand` front face (calibration-independent, same `Y = 0` plane) yields **`28.93 ± 0.12 mm`** (`s = 0.9643`, `-3.6%` typical A4 printer shrink):

- Projecting the **unshifted exact CAD model** (`282 mm` baseplate rail, `240 mm` M5-bolted roller span, `Ø16` rollers, `46 × 103 mm` stands) onto `G1 (Front)` drops the 6-landmark error from **`110.2 px` (`5.2 mm`) at `30.00 mm`** down to **`14.1 px` (`0.67 mm`) at `28.93 mm`**, and snaps cleanly onto the independent oblique view **`G5 (High-Front)`**.
- Both scales are preserved in [`zero_6tag_poses_cad.json`](zero_6tag_poses_cad.json) and separate CSVs; camera orientation (`R_cad_to_cam`, yaw/pitch/roll) is **100% invariant** to scale.

![CAD Ground-Truth Verification](figures/zero_pose_cad_verification.png)

---

## Archived comparison of the two earlier pose scales (`G1–G7`)

| Group | Label | `C_cad` @ `28.93 mm` `(X, Y, Z)` mm | `C_cad` @ `30.00 mm` `(X, Y, Z)` mm | Yaw | Pitch Down | Roll | 6-Tag RMS |
|---|---|---:|---:|---:|---:|---:|---:|
| **G1** | Front (level) | `(+7.6, -312.1, +62.2)` | `(+7.9, -323.7, +64.5)` | `-1.1°` | `+0.3°` | `+0.5°` | `1.62 px` |
| **G2** | Left (level) | `(-68.8, -295.2, +63.8)` | `(-71.4, -306.2, +66.1)` | `+9.1°` | `+0.6°` | `+0.4°` | `1.67 px` |
| **G3** | Right (level) | `(+119.6, -275.1, +60.8)` | `(+124.0, -285.3, +63.0)` | `-16.1°` | `-0.1°` | `+0.5°` | `1.99 px` |
| **G4** | Low-Front | `(-3.9, -323.0, +52.4)` | `(-4.0, -335.0, +54.3)` | `-0.0°` | `-9.5°` | `+0.3°` | `1.74 px` |
| **G5** | High-Front | `(-5.3, -303.5, +149.3)` | `(-5.5, -314.7, +154.8)` | `+0.7°` | `+11.0°` | `+0.2°` | `2.25 px` |
| **G6** | High-Right | `(+105.0, -277.6, +147.2)` | `(+108.9, -287.9, +152.7)` | `-14.3°` | `+10.6°` | `+0.2°` | `2.94 px` |
| **G7** | High-Left | `(-111.8, -272.8, +151.2)` | `(-115.9, -282.9, +156.8)` | `+15.8°` | `+11.3°` | `+0.2°` | `2.57 px` |

### Historical pose accuracy budget at the image-estimated scale

- **Reprojection RMS (all 28 frames):** mean **`1.57 px`** (`~0.08 mm`), max `2.01 px`
- **Within-group stationary repeatability (4 shots/group):** **`0.14 mm`** position, **`0.016°`** orientation
- **Leave-one-tag-out cross-validation (all 7 groups × 4 stand tags):** mean **`0.35 mm`** position (`0.05 mm` depth, `0.34 mm` lateral; max `0.94 mm`), **`0.059°`** orientation (max `0.174°`); with 6 tags on `G5`: **`0.12 mm`** / **`0.022°`**
- **Independent fixed-CAD projection check:** **`0.67 mm`** RMS across the 240 mm M5-bolted rollers and 282 mm front rail
- **Historical scale uncertainty estimate before physical measurement:** `±0.46%` (`±1.5 mm` 1σ radial distance at `~323 mm`). The operator supplied the new black-border reading without an uncertainty estimate.

---

## Files Included

| File | Description |
|---|---|
| [`camera_poses_cad_28p70mm.csv`](camera_poses_cad_28p70mm.csv) | Current camera poses at the measured 28.7 mm scale |
| [`tag_map_cad_28p70mm.csv`](tag_map_cad_28p70mm.csv) | Current positions of the six fixed tags and their corners |
| [`zero_drift_cameras_3d.html`](zero_drift_cameras_3d.html) | Standalone interactive 3D camera + CAD rig viewer (drag/zoom + scale toggle + live table) |
| [`zero_6tag_poses_cad.json`](zero_6tag_poses_cad.json) | Complete structured JSON (both scales, `R_cad_to_cam`, `rvec`, `tvec`, tag corners, CAD spec, accuracy budget) |
| [`camera_poses_cad_28p93mm.csv`](camera_poses_cad_28p93mm.csv) | Earlier poses using the image-estimated 28.93 mm scale |
| [`camera_poses_cad_30p00mm.csv`](camera_poses_cad_30p00mm.csv) | `G1–G7` camera poses in CAD frame (`30.00 mm` nominal scale) |
| [`tag_map_cad_28p93mm.csv`](tag_map_cad_28p93mm.csv) | 6 reliable AprilTag centers & 4 corners in CAD frame (`28.93 mm` scale) |
| [`figures/zero_drift_3d_camera_poses.png`](figures/zero_drift_3d_camera_poses.png) | 4-panel static 3D + orthographic (XY/YZ/XZ) camera layout figure |
| [`figures/zero_pose_cad_verification.png`](figures/zero_pose_cad_verification.png) | Unshifted CAD wireframe overlay on `G1` & `G5` + coplanar 46 mm ruler + LOTO chart |
| [`figures/zero_drift_apriltags_annotated.png`](figures/zero_drift_apriltags_annotated.png) | All 8 decoded `tag36h11` AprilTag IDs (`ID 0–7`) annotated on `IMG_20261209_182843.jpg` |

The static layout below documents the earlier reconstruction. The standalone viewer opens at the measured 28.7 mm scale.

![Earlier 3D camera poses](figures/zero_drift_3d_camera_poses.png)
