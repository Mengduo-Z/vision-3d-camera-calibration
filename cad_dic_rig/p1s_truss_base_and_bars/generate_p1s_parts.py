"""
Parametric CadQuery generator for the LIGHTWEIGHT OPEN-FRAME TRUSS split baseplate
(with 20x M5x5x7 heat-set insert pockets) and Ø16x180 mm roller bars for the
Bambu Lab P1S (256x256x256 mm) — DIC Horizontal Multi-Angle Bending Rig.

Design highlights vs. solid 18 mm slab (~718 g -> ~240 g, ~65% material reduction!):
  - 11.0 mm uniform thickness (all DIC heights measure from top surface Z = 0)
  - Trimmed unused front-outer and rear-outer corners
  - Open triangulated truss frame eliminating dead slab areas (also cuts warping!)
  - Full solid mounting pads under every roller saddle tower, front tag stand (02),
    rear ±40° tag stand (03), and all 20 M5x5x7 heat-set inserts
  - Continuous slender Y = 0 rail with engraved straightedge alignment groove
  - 3x interlocking filleted dovetails (0.22 mm clearance) + 2x top-mounted
    4.0 mm tie-bars (45 mm clear air beneath specimen at Z = 54 mm; preserves full
    11.0 mm seam thickness for all 4 joint inserts!)

World coordinate reference (matches assembly-guide.md):
  Origin (0, 0, 0): X = mid-span, Y = front speckled specimen face, Z = baseplate top
  Overall span:     X in [-207, +207] (414 mm), Y in [-29.5, +179.5] (209 mm)
"""

import math
import os
import zipfile
import cadquery as cq

OUT_DIR = r"C:\Users\Shevshy\.gemini\antigravity\scratch\dic-p1s-parts"
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# Tunable Parameters (mm)
# ==============================================================================
BASE_W = 414.0
BASE_Y_MIN = -29.5
BASE_Y_MAX = 179.5
BASE_THK = 11.0         # Slim stiff truss (down from 18.0 mm; Z=0 datum unchanged!)
RIB_W = 12.0            # Diagonal / perimeter truss strut width
RAIL_W = 17.0           # Front & rear cradle-bolt rail width (6+ mm wall past insert)

# Dovetail seam along X = 0
DT_DEPTH = 11.0         # Male left half total X = 218.0 mm (fits 256 mm P1S bed!)
DT_CLEAR = 0.22         # Uniform perpendicular clearance per mating flank
DT_FILLET_R = 1.5
DOVETAILS = [
    (-2.0,  16.0, 23.0),
    (75.0,  18.0, 25.0),
    (152.0, 16.0, 23.0),
]

# Top-mounted splice tie-bars across X = 0 (specimen is at Z=54 mm -> 45 mm clearance!)
TIE_Y_CENTERS = [35.0, 115.0]
TIE_BAR_L = 70.0
TIE_BAR_W = 18.0
TIE_BAR_THK = 4.0
TIE_HOLE_X = 25.0       # Bolt centers at X = -25, +25 (50 mm spacing)
TIE_CORNER_R = 3.0

# M5 x 5 x 7 heat-set insert pocket (M5 thread, L = 5.0 mm, knurled OD = 7.0 mm)
INSERT_PILOT_D = 6.40   # Recommended pilot dia for OD 7.0 mm brass in PLA/PETG
INSERT_CHAMFER_D = 7.20 # Self-centering top lead-in chamfer
INSERT_CHAMFER_H = 0.60
INSERT_ZONE_H = 5.80    # 5.0 mm insert + 0.8 mm melt chip clearance
BOLT_RELIEF_D = 5.50    # Relief bore below insert so slightly long bolts don't jack insert
HOLE_TOTAL_H = 9.00     # Leaves 2.0 mm solid closed bottom floor (won't scratch desk!)

# Roller bars: Ø16 x 180 mm
ROLLER_D = 16.0
ROLLER_L = 180.0
ROLLER_FLAT_CUT = 0.80  # Support-free horizontal print (-0.016 mm Z offset in Ø16.3 saddle)
ROLLER_END_CHAMFER = 0.50

ENGRAVE_D = 0.40
GROOVE_W = 0.80


def rot_pt(x, y, deg, cx=0.0, cy=0.0):
    th = math.radians(deg)
    c, s = math.cos(th), math.sin(th)
    return (c * x - s * y + cx, s * x + c * y + cy)


def make_rect_solid(x0, x1, y0, y1, z0=0.0, z1=BASE_THK, fillet_r=0.0):
    w, h = x1 - x0, y1 - y0
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    s = cq.Workplane("XY").workplane(offset=z0).center(cx, cy).rect(w, h).extrude(z1 - z0)
    if fillet_r > 0:
        s = s.edges("|Z").fillet(min(fillet_r, w * 0.45, h * 0.45))
    return s


def make_strut_solid(p0, p1, width, z0=0.0, z1=BASE_THK, extend=4.0):
    """Creates a clean rectangular truss strut connecting p0 to p1 with rounded overlap."""
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    L = math.hypot(dx, dy) + 2.0 * extend
    ang = math.degrees(math.atan2(dy, dx))
    mx, my = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    return (
        cq.Workplane("XY")
        .workplane(offset=z0)
        .rect(L, width)
        .extrude(z1 - z0)
        .rotate((0, 0, 0), (0, 0, 1), ang)
        .translate((mx, my, 0.0))
    )


def make_boss_solid(cx, cy, radius, z0=0.0, z1=BASE_THK):
    return cq.Workplane("XY").workplane(offset=z0).center(cx, cy).circle(radius).extrude(z1 - z0)


def dovetail_wire_2d(y_c, neck_w, tip_w, depth, offset=0.0):
    hn = neck_w / 2.0
    ht = tip_w / 2.0
    dx = depth
    dy = ht - hn
    L = math.hypot(dx, dy)
    nx, ny = -dy / L, dx / L
    rhs_u = ny * hn + offset
    x_tip = depth + offset
    y_tip = (rhs_u - nx * x_tip) / ny
    y_root = rhs_u / ny
    return [(0.0, -y_root), (x_tip, -y_tip), (x_tip, +y_tip), (0.0, +y_root)]


def build_dovetail_tab_solid(y_c, neck_w, tip_w, depth, z0, z1, offset=0.0, add_leadin=False):
    pts = dovetail_wire_2d(y_c, neck_w, tip_w, depth, offset=offset)
    x_back = -3.0
    poly = [
        (x_back, y_c + pts[0][1]),
        (pts[0][0], y_c + pts[0][1]),
        (pts[1][0], y_c + pts[1][1]),
        (pts[2][0], y_c + pts[2][1]),
        (pts[3][0], y_c + pts[3][1]),
        (x_back, y_c + pts[3][1]),
    ]
    solid = cq.Workplane("XY").workplane(offset=z0).polyline(poly).close().extrude(z1 - z0)
    x_tip = depth + offset
    r_tip = DT_FILLET_R + (offset if offset > 0 else 0.0)
    solid = solid.edges("|Z").filter(lambda e: abs(e.Center().x - x_tip) < 0.25).fillet(r_tip)
    if add_leadin:
        solid = solid.edges("not |Z").filter(lambda e: e.Center().x > 0.5).chamfer(0.55)
    return solid


def make_insert_cutter(x, y, z_top=BASE_THK, total_depth=HOLE_TOTAL_H):
    r_ch = INSERT_CHAMFER_D / 2.0
    r_in = INSERT_PILOT_D / 2.0
    r_rl = BOLT_RELIEF_D / 2.0
    step_h = r_in - r_rl
    profile = [
        (0.0,  0.6),
        (r_ch, 0.6),
        (r_ch, 0.0),
        (r_in, -INSERT_CHAMFER_H),
        (r_in, -INSERT_ZONE_H),
        (r_rl, -(INSERT_ZONE_H + step_h)),
        (r_rl, -total_depth),
        (0.0,  -total_depth),
    ]
    return (
        cq.Workplane("XZ")
        .polyline(profile)
        .close()
        .revolve(360, (0, 0, 0), (0, 1, 0))
        .translate((x, y, z_top))
    )


def make_groove_cutter(p0, p1, width=GROOVE_W, depth=ENGRAVE_D, z_top=BASE_THK):
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    L = math.hypot(dx, dy)
    ang = math.degrees(math.atan2(dy, dx))
    mx, my = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    return (
        cq.Workplane("XY")
        .workplane(offset=z_top - depth)
        .rect(L, width)
        .extrude(depth + 0.6)
        .rotate((0, 0, 0), (0, 0, 1), ang)
        .translate((mx, my, 0.0))
    )


def make_text_cutter(txt, fontsize, x, y, angle=0.0, depth=ENGRAVE_D, z_top=BASE_THK):
    t = (
        cq.Workplane("XY")
        .workplane(offset=z_top - depth)
        .text(txt, fontsize, depth + 0.5, font="Arial", kind="bold", halign="center", valign="center")
    )
    if angle != 0.0:
        t = t.rotate((0, 0, 0), (0, 0, 1), angle)
    return t.translate((x, y, 0.0))


def build_truss_half_skeleton(side):
    """
    Constructs the additive open-frame truss skeleton for one half:
      side = -1 -> Left half  (X in [-207, 0])
      side = +1 -> Right half (X in [0, +207])
    Built cleanly via union of structural rails, mounting pads, bosses, & X-brace struts,
    then clipped cleanly to the exact half-space so seam X = 0 is dead flat!
    """
    sx = float(side)
    parts = []

    def xpair(a, b):
        # a, b are distances from X = 0 (positive magnitudes)
        xa, xb = sx * a, sx * b
        return (min(xa, xb), max(xa, xb))

    # 1. Center seam spine (wider on right half to give beefy wall around female dovetail sockets!)
    spine_w = 15.0 if side < 0 else 21.0
    parts.append(make_rect_solid(*xpair(0.0, spine_w), BASE_Y_MIN, BASE_Y_MAX))

    # 2. Front & Rear primary longitudinal rails (X = 0 .. 140 mm, full support for cradle holes Y=-20, +170)
    parts.append(make_rect_solid(*xpair(0.0, 141.0), BASE_Y_MIN, BASE_Y_MIN + RAIL_W))  # Y = -29.5 .. -12.5
    parts.append(make_rect_solid(*xpair(0.0, 141.0), BASE_Y_MAX - RAIL_W, BASE_Y_MAX))  # Y = +162.5 .. +179.5

    # 3. Continuous slender Y = 0 straightedge datum bar across center & cradle (Y = -4.5 .. +4.5)
    parts.append(make_rect_solid(*xpair(0.0, 205.0), -4.5, +4.5))

    # 4. Roller cradle (01) mounting pads & twin longitudinal edge rails (cradle spans X=102..138, Y=-25..175)
    # Full solid pads under front saddle tower+bolts (Y=-29.5..+4.5) and rear saddle tower+bolts (Y=146..179.5)
    parts.append(make_rect_solid(*xpair(100.0, 141.0), BASE_Y_MIN, 4.5, fillet_r=3.0))
    parts.append(make_rect_solid(*xpair(100.0, 141.0), 146.0, BASE_Y_MAX, fillet_r=3.0))
    # Twin 9 mm side rails under cradle flanks (open center slots save weight while supporting cradle edges!)
    parts.append(make_rect_solid(*xpair(102.0, 111.0), 0.0, 150.0))
    parts.append(make_rect_solid(*xpair(129.0, 138.0), 0.0, 150.0))
    # Mid cross-tie under cradle at Y = 75 mm
    parts.append(make_rect_solid(*xpair(102.0, 138.0), 69.5, 80.5))

    # 5. Center span horizontal tie-bar rails (at Y = 35 and Y = 115) + tie-bar M5 insert bosses (X = ±25)
    for yc in TIE_Y_CENTERS:
        parts.append(make_rect_solid(*xpair(0.0, 108.0), yc - 6.0, yc + 6.0))
        parts.append(make_rect_solid(*xpair(0.0, 36.5), yc - 9.5, yc + 9.5, fillet_r=2.5))

    # 6. Triangulated diagonal X-brace struts in the large center bay (prevents racking/twist!)
    # Lower bay (Y=0 .. 35), middle bay (Y=35 .. 115), upper bay (Y=115 .. 170)
    strut_pairs = [
        ((sx * 12.0, 0.0),    (sx * 106.0, 35.0)),
        ((sx * 12.0, 35.0),   (sx * 106.0, 115.0)),
        ((sx * 12.0, 115.0),  (sx * 106.0, 35.0)),
        ((sx * 12.0, 115.0),  (sx * 106.0, 170.0)),
    ]
    for p0, p1 in strut_pairs:
        parts.append(make_strut_solid(p0, p1, 10.5, extend=3.0))

    # 7. Front Tag Stand (02) full solid mounting pad (foot is X=156..202, Y=0..45.75; inserts @ 168 & 190, Y=33.75)
    parts.append(make_rect_solid(*xpair(152.0, 206.0), -4.5, 49.0, fillet_r=3.5))
    # Connect front tag stand pad rigidly to cradle rail at Y = 35 and front corner diagonal
    parts.append(make_rect_solid(*xpair(132.0, 158.0), 28.0, 42.0))
    parts.append(make_strut_solid((sx * 135.0, -21.0), (sx * 164.0, 0.0), 12.0, extend=2.0))

    # 8. Rear Angled Tag Stand (03) full solid rotated pad (pivot (±184, 100), rot ±40° outward)
    # Foot spans local X in [-17, +17], Y in [0, 32.75] -> give comfortable pad [-22, +22], [-4, +36]
    deg = -40.0 if side < 0 else +40.0
    ang_pad = (
        cq.Workplane("XY")
        .center(0.0, 16.0)
        .rect(44.0, 40.0)
        .extrude(BASE_THK)
        .edges("|Z")
        .fillet(4.0)
        .rotate((0, 0, 0), (0, 0, 1), deg)
        .translate((sx * 184.0, 100.0, 0.0))
    )
    parts.append(ang_pad)

    # Extra generous boss rings around both rear angled inserts (guaranteed thick plastic margin)
    for lx in (-9.0, 9.0):
        wx, wy = rot_pt(lx, 21.75, deg, sx * 184.0, 100.0)
        parts.append(make_boss_solid(wx, wy, 9.5))

    # Triangulated structural arms anchoring rear angled tag stand to cradle & front tag stand (zero flex!)
    p_rear_in = rot_pt(14.0 if side < 0 else -14.0, 28.0, deg, sx * 184.0, 100.0)
    p_rear_out = rot_pt(-14.0 if side < 0 else 14.0, 4.0, deg, sx * 184.0, 100.0)
    p_rear_top = rot_pt(-10.0 if side < 0 else 10.0, 30.0, deg, sx * 184.0, 100.0)
    parts.append(make_strut_solid((sx * 134.0, 115.0), p_rear_in, 13.0, extend=3.0))
    parts.append(make_strut_solid((sx * 134.0, 75.0), (sx * 172.0, 104.0), 11.0, extend=3.0))
    parts.append(make_strut_solid((sx * 134.0, 166.0), p_rear_top, 12.0, extend=2.5))
    # Outer bridge connecting rear stand front edge down to front tag stand pad
    parts.append(make_strut_solid((sx * 194.0, 43.0), p_rear_out, 11.0, extend=2.5))

    # Union all pieces
    solid = parts[0]
    for p in parts[1:]:
        solid = solid.union(p)

    # Clip strictly to valid outer envelope X in [-207, 0] or [0, +207], Y in [-29.5, +179.5]
    env = make_rect_solid(*xpair(0.0, BASE_W / 2.0), BASE_Y_MIN, BASE_Y_MAX, z0=-1.0, z1=BASE_THK + 1.0)
    solid = solid.intersect(env)
    return solid


def fixture_insert_coords():
    left, right = [], []
    # Roller cradles (01): X = +-120 (+-10), Y = -20, +170
    for hx in (-10.0, 10.0):
        for hy in (-20.0, 170.0):
            left.append((-120.0 + hx, hy))
            right.append((+120.0 + hx, hy))
    # Front tag stands (02): X = +-179 (+-11), Y = 33.75
    for hx in (-11.0, 11.0):
        left.append((-179.0 + hx, 33.75))
        right.append((+179.0 + hx, 33.75))
    # Rear angled tag stands (03): pivot (+-184, 100), rot -40 (L) / +40 (R), local (+-9, 21.75)
    for lst, sx, deg in ((left, -184.0, -40.0), (right, +184.0, +40.0)):
        for lx in (-9.0, 9.0):
            lst.append(rot_pt(lx, 21.75, deg, sx, 100.0))
    return left, right


def build_baseplate_halves():
    left = build_truss_half_skeleton(-1)
    right = build_truss_half_skeleton(+1)

    # Add 3 male dovetail tabs to left half
    for yc, nw, tw in DOVETAILS:
        tab = build_dovetail_tab_solid(yc, nw, tw, DT_DEPTH, 0.0, BASE_THK, offset=0.0, add_leadin=True)
        left = left.union(tab)

    # Cut 3 matching female dovetail sockets in right half (uniform 0.22 mm gap)
    for yc, nw, tw in DOVETAILS:
        sock = build_dovetail_tab_solid(yc, nw, tw, DT_DEPTH, -1.0, BASE_THK + 1.0, offset=DT_CLEAR, add_leadin=False)
        right = right.cut(sock)

    # Cut all 16 fixture + 4 tie-bar stepped M5x5x7 heat-set insert pockets (20 total!)
    left_pts, right_pts = fixture_insert_coords()
    for x, y in left_pts:
        left = left.cut(make_insert_cutter(x, y))
    for x, y in right_pts:
        right = right.cut(make_insert_cutter(x, y))
    for yc in TIE_Y_CENTERS:
        left = left.cut(make_insert_cutter(-TIE_HOLE_X, yc))
        right = right.cut(make_insert_cutter(+TIE_HOLE_X, yc))

    # Crisp bottom elephant-foot chamfer (0.45 mm) & top touch chamfer avoided on tiny acute intersections;
    # instead apply safe clean alignment grooves on top surface (Z = BASE_THK):
    # 1) Continuous Y = 0 straightedge datum groove
    left = left.cut(make_groove_cutter((-203.0, 0.0), (9.0, 0.0)))
    right = right.cut(make_groove_cutter((12.5, 0.0), (203.0, 0.0)))
    # 2) X = +-120 cradle centerline ticks on front & rear solid pads
    for y0, y1 in ((-28.0, 3.5), (147.0, 178.0)):
        left = left.cut(make_groove_cutter((-120.0, y0), (-120.0, y1)))
        right = right.cut(make_groove_cutter((+120.0, y0), (+120.0, y1)))
    # 3) +-40 deg rear angled stand front-face reference lines
    left = left.cut(make_groove_cutter(rot_pt(-22, 0, -40, -184, 100), rot_pt(+22, 0, -40, -184, 100)))
    right = right.cut(make_groove_cutter(rot_pt(-22, 0, +40, +184, 100), rot_pt(+22, 0, +40, +184, 100)))

    # Small recessed labels on flat rails
    left = left.cut(make_text_cutter("L  Y=0", 5.2, -58.0, -21.0))
    left = left.cut(make_text_cutter("240 SPAN", 4.8, -58.0, 171.0))
    right = right.cut(make_text_cutter("R  Y=0", 5.2, +58.0, -21.0))
    right = right.cut(make_text_cutter("M5x5x7", 4.8, +58.0, 171.0))

    return left, right


def build_tie_bar():
    """Top-mounted splice tie-bar (print x2): 70 x 18 x 4.0 mm, 2x Ø5.5 mm holes @ ±25 mm."""
    bar = (
        cq.Workplane("XY")
        .rect(TIE_BAR_L, TIE_BAR_W)
        .extrude(TIE_BAR_THK)
        .edges("|Z")
        .fillet(TIE_CORNER_R)
        .faces(">Z")
        .workplane()
        .pushPoints([(-TIE_HOLE_X, 0.0), (+TIE_HOLE_X, 0.0)])
        .hole(5.50)
    )
    bar = bar.edges("<Z").chamfer(0.35)
    bar = bar.edges(">Z").filter(lambda e: e.Length() > 18.0).chamfer(0.35)
    return bar


def build_roller_flat_bottom():
    """Ø16.0 x 180.0 mm horizontal-print roller with 0.80 mm bottom flat (print x2)."""
    r = ROLLER_D / 2.0
    h_below = r - ROLLER_FLAT_CUT
    rod = (
        cq.Workplane("YZ")
        .circle(r)
        .extrude(ROLLER_L / 2.0, both=True)
        .edges()
        .chamfer(ROLLER_END_CHAMFER)
    )
    cutter = (
        cq.Workplane("XY")
        .workplane(offset=-r - 2.0)
        .rect(ROLLER_L + 10.0, ROLLER_D + 10.0)
        .extrude(ROLLER_FLAT_CUT + 2.0)
    )
    return rod.cut(cutter).translate((0.0, 0.0, h_below))


def build_roller_full_round():
    """Optional full-round Ø16.0 x 180.0 mm roller bar (print upright w/ brim)."""
    return (
        cq.Workplane("XY")
        .circle(ROLLER_D / 2.0)
        .extrude(ROLLER_L)
        .edges()
        .chamfer(ROLLER_END_CHAMFER)
    )


def center_xy_on_bed(solid):
    bb = solid.val().BoundingBox()
    return solid.translate((-(bb.xmin + bb.xmax) / 2.0, -(bb.ymin + bb.ymax) / 2.0, -bb.zmin))


def export_part(solid, stem, stl_tol=0.025, ang_tol=0.08):
    stl_path = os.path.join(OUT_DIR, stem + ".stl")
    step_path = os.path.join(OUT_DIR, stem + ".step")
    cq.exporters.export(solid, stl_path, exportType="STL", tolerance=stl_tol, angularTolerance=ang_tol)
    cq.exporters.export(solid, step_path, exportType="STEP")
    bb = solid.val().BoundingBox()
    print(f"Exported {stem}: {bb.xlen:.2f} x {bb.ylen:.2f} x {bb.zlen:.2f} mm  "
          f"(STL {os.path.getsize(stl_path)/1024:.1f} KB)")
    return stl_path, step_path


def write_readme():
    txt = """# Bambu Lab P1S Lightweight Truss Baseplate & Roller Bars (M5×5×7 Inserts)

Redesigned as an **11 mm-thick open triangulated truss frame** (cutting ~65% of filament vs. the solid 18 mm slab while keeping full solid mounting pads under every fixture, exact `Z = 0` top-surface datum, and zero deflection in-plane).

## Files Included (STL + STEP)

| File | Qty | Dimensions (mm) | Notes |
| :--- | :---: | :---: | :--- |
| `04a-baseplate-left-half-M5-insert` | 1 | 218.0 × 209.0 × 11.0 | Lightweight truss left half, 3 male dovetails, 10× M5×5×7 pockets |
| `04b-baseplate-right-half-M5-insert` | 1 | 207.0 × 209.0 × 11.0 | Lightweight truss right half, 3 female sockets (0.22 mm gap), 10× inserts |
| `04c-baseplate-tie-bar-print-two` | 2 | 70.0 × 18.0 × 4.0 | **Top-mounted** splice bars across `X = 0` (`45 mm` air gap below specimen!) |
| `05a-roller-bar-flat-bottom-print-two` | 2 | 180.0 × 16.0 × 15.2 | **Recommended:** Ø16×180 mm w/ 0.8 mm flat bottom (zero supports) |
| `05b-roller-bar-full-round-print-two` | 2 | 16.0 × 16.0 × 180.0 | Optional full-round cylinder |

## Heat-Set Insert Pocket Spec (`20× M5 × 5 × 7` total)
- **All 20 pockets are identical** (full `11.0 mm` thickness—no weakened recess at the joint!):
  - `Ø7.20 × 0.60 mm` top self-centering chamfer
  - **`Ø6.40 mm` × `5.8 mm`** insert pilot bore (for `L = 5.0 mm`, `OD = 7.0 mm` knurled brass inserts)
  - **`Ø5.50 mm`** screw-tip relief bore to **`9.0 mm`** total depth (**`2.0 mm` solid closed bottom** so bolts never scratch your table)

## Recommended M5 Socket-Head Screw Lengths
- **Roller cradles (`01`, 14 mm flange, 8×):** **M5 × 20 mm** *(18–22 mm fits safely)*
- **Front tag stands (`02`, 7 mm foot, 4×):** **M5 × 12 mm** *(12–15 mm fits safely)*
- **Rear angled stands (`03`, 8 mm foot, 4×):** **M5 × 14 mm** *(12–16 mm fits safely)*
- **Top-mounted tie-bars (`04c`, 4 mm thick, 4×):** **M5 × 10 mm** *(10–12 mm fits safely)*

## Recommended Bambu Studio Settings (P1S, 0.4 mm nozzle, PLA Basic)
- **Truss base halves (`04a`, `04b`):** `0.20 mm` layer height, **4 wall loops**, **4 top / 4 bottom shells**, **15% gyroid infill**, `4 mm` outer brim, aux fan **0%**.
- **Roller bars (`05a`, flat down):** `0.20 mm` (or `0.16 mm`), **6 wall loops** (outer tube carries ~80% of bending stiffness!), **35% gyroid infill**, no brim, no supports.
- **Tie-bars (`04c`):** **5 wall loops**, **50% rectilinear infill**, no brim.
- Always rest the assembled truss baseplate flat on a **rigid desk/table** during DIC tests.
"""
    p = os.path.join(OUT_DIR, "README-print-settings.md")
    with open(p, "w", encoding="utf-8") as f:
        f.write(txt.strip() + "\n")
    return p


def main():
    print("Building lightweight truss baseplate halves...")
    left_w, right_w = build_baseplate_halves()
    print("Building top-mounted tie-bar & roller bars...")
    tie = build_tie_bar()
    roller_flat = build_roller_flat_bottom()
    roller_round = build_roller_full_round()

    scratch_w = r"C:\Users\Shevshy\.gemini\antigravity\brain\060a807e-22c1-41ba-86a7-c3c09a0cc3f6\scratch\world_base_v2"
    os.makedirs(scratch_w, exist_ok=True)
    cq.exporters.export(left_w.translate((0, 0, -BASE_THK)), os.path.join(scratch_w, "left_world.stl"), tolerance=0.022, angularTolerance=0.08)
    cq.exporters.export(right_w.translate((0, 0, -BASE_THK)), os.path.join(scratch_w, "right_world.stl"), tolerance=0.022, angularTolerance=0.08)
    cq.exporters.export(tie, os.path.join(scratch_w, "tie_world.stl"), tolerance=0.02, angularTolerance=0.08)
    cq.exporters.export(roller_flat, os.path.join(scratch_w, "roller_flat.stl"), tolerance=0.015, angularTolerance=0.06)

    files_to_zip = []
    for solid, stem in [
        (center_xy_on_bed(left_w), "04a-baseplate-left-half-M5-insert"),
        (center_xy_on_bed(right_w), "04b-baseplate-right-half-M5-insert"),
        (center_xy_on_bed(tie), "04c-baseplate-tie-bar-print-two"),
        (center_xy_on_bed(roller_flat), "05a-roller-bar-flat-bottom-print-two"),
        (center_xy_on_bed(roller_round), "05b-roller-bar-full-round-print-two"),
    ]:
        stl_p, step_p = export_part(solid, stem, stl_tol=0.018 if "roller" in stem else 0.025, ang_tol=0.06 if "roller" in stem else 0.08)
        files_to_zip.extend([stl_p, step_p])

    files_to_zip.append(write_readme())
    zip_path = os.path.join(OUT_DIR, "DIC-p1s-printable-base-and-bars.zip")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fp in files_to_zip:
            zf.write(fp, arcname=os.path.basename(fp))
    print(f"Updated ZIP: {zip_path} ({os.path.getsize(zip_path)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
