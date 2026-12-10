# DIC Horizontal Multi-Angle Rig — 3D-Printable CAD Files (Bambu Lab P1S)

Complete CAD package for the horizontal 3-point bending DIC rig used with the `300 × 150 × 10 mm` speckled specimen (`240 mm` roller span) and multi-angle AprilTag (`tag36h11`) camera pose estimation, adapted for a **Bambu Lab P1S (`256 × 256 × 256 mm`)** with **`M5 × 5 × 7` brass heat-set inserts**.

## Folder Layout

| Path | Contents |
| :--- | :--- |
| `original_parts/` | Original roller cradle (`01`), front tag stand (`02`), rear `±40°` angled tag stand (`03`) STLs (`print ×2` each) and `assembly-guide.md` |
| `p1s_truss_base_and_bars/step/` | Ready-to-use B-Rep `.step` files for the split `11 mm` open-frame truss baseplate (`04a`, `04b`), top-mounted tie-bars (`04c`), and `Ø16 × 180 mm` roller bars (`05a` recommended flat-bottom, `05b` optional full-round) |
| `p1s_truss_base_and_bars/stl/` | Matching watertight `.stl` meshes of all 5 parts |
| `p1s_truss_base_and_bars/DIC-p1s-base-and-bars-PLA-Basic.3mf` | Pre-arranged 3-plate Bambu Studio project (`P1S 0.4 nozzle`, `Bambu PLA Basic`, `Textured PEI`, `387 g` total / `9h 15m`) |
| `p1s_truss_base_and_bars/generate_p1s_parts.py` | Parametric CadQuery generator source (adjustable insert pilot bore, dovetail clearance, thickness) |
| `figures/` | Assembly drawing (`dic_assembly_figure.png`), lightweight truss comparison (`dic_p1s_lightweight_base.png`), and `05a` vs `05b` roller bar guide (`dic_05a_vs_05b_rollers.png`) |

## Lightweight Split Truss Baseplate & Roller Bars (`04a`–`05b`)

- **Split at `X = 0` for P1S `256 × 256 mm` bed:** Left half `04a` (`217 × 209 × 11 mm`) + Right half `04b` (`206 × 209 × 11 mm`) join vertically via **3 interlocking filleted dovetails (`0.22 mm` clearance)** and **2 top-mounted `4 mm` tie-bars (`04c`, `70 × 18 × 4 mm`)** with `45 mm` vertical clearance below the specimen (`Z = 54 mm`).
- **20× `M5 × 5 × 7` heat-set insert pockets** (16 fixture holes + 4 tie-bar holes, all identical `11 mm` thickness):
  - Top lead-in chamfer: `Ø7.20 × 0.60 mm`
  - Insert pilot bore: **`Ø6.40 mm` × `5.8 mm`** deep (for `L = 5.0 mm`, `OD = 7.0 mm` knurled brass inserts)
  - Bolt-tip relief bore: **`Ø5.50 mm`** to **`9.0 mm`** total depth (`2.0 mm` solid closed bottom)
- **Engraved top-surface alignment grooves:** `Y = 0` straightedge coplanar datum, `X = ±120 mm` roller cradle centerlines, and `±40°` rear stand front-face guides.
- **Roller bars (`Ø16 × 180 mm`, print `2× 05a`):** `05a` has a `0.8 mm` flat shaved off the underside (`6.97 mm` bed chord) for support-free horizontal printing, high axial bending strength, and anti-roll keying in the `Ø16.3 mm` cradle saddles (`ΔZ = −0.016 mm`); `05b` is an optional full-round reference cylinder.

## Recommended M5 Socket-Head Screw Lengths

- `01` roller cradles (`14 mm` flange, 8×): **M5 × 20 mm** *(18–22 mm max)*
- `02` front tag stands (`7 mm` foot, 4×): **M5 × 12 mm** *(12–15 mm max)*
- `03` rear angled stands (`8 mm` foot, 4×): **M5 × 14 mm** *(12–16 mm max)*
- `04c` top tie-bars (`4 mm` thick, 4×): **M5 × 10 mm** *(10–12 mm max)*

## Assembly & Comparison Figures

![Assembly & Layout Figure](figures/dic_assembly_figure.png)

![Lightweight Open-Frame Truss Comparison](figures/dic_p1s_lightweight_base.png)

![05a vs 05b Support Roller Bars](figures/dic_05a_vs_05b_rollers.png)
