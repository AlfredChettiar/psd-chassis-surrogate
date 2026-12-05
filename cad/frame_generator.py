"""
Generic double-cradle motorcycle frame -> IGES tube mid-surfaces.

Built from scratch with generic proportions (not any production frame).
Every tube is written as an exact rational B-spline surface (IGES entity 128):
straight tubes are cylinders, bends are torus sections. Consecutive segments
of one bent tube share identical boundary circles (same seam, same frame),
so HyperMesh sees them as shared edges after import.

Coordinate system (mm): X rearward, Y to rider's right, Z up.
Origin: ground plane, directly below the front axle.

Outputs (in ./out):
  frame_all.igs            all groups, IGES level = group number
  <GROUP>.igs              one file per group (import each into its own comp)
  centerlines.igs          tube centrelines (lines + rational arcs)
  tube_groups.csv          OD, baseline t, mid-surface radius, DOE bounds
  hardpoints.csv           axles, steering axis, pivot, shock and engine mounts
  lumped_masses.csv        generic non-structural masses for the loaded case
  preview.png              quick render of the mid-surfaces
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "out"

# ----------------------------------------------------------------------------
# 1. Tube groups: 6 design variables (T1..T6) + fixed parts
# ----------------------------------------------------------------------------
@dataclass
class Group:
    gid: int          # IGES level
    key: str          # file / component name
    label: str        # IGES entity label (<= 8 chars)
    desc: str
    od: float         # outer diameter, mm
    t: float          # baseline wall thickness, mm
    design: bool      # True = DOE thickness variable
    r_override: float | None = None   # shared mid-surface radius for the continuous loop tube

    @property
    def r_mid(self) -> float:
        return self.r_override if self.r_override else (self.od - self.t) / 2.0


LOOP_OD, LOOP_T_REF = 28.0, 2.0
LOOP_R = (LOOP_OD - LOOP_T_REF) / 2.0   # 13.0 mm

GROUPS = {
    "T1": Group(1, "T1_BACKBONE", "T1BACKBN", "Backbone tube (single)", 40.0, 2.0, True),
    # T2-T5 form one continuous bent loop tube per side (down tube -> cradle -> upright -> seat rail):
    # same OD, one shared mid-surface radius so the segment edges coincide; only wall thickness differs.
    "T2": Group(2, "T2_DOWNTUBE", "T2DOWNTB", "Down tubes L/R incl. lower front bend", 28.0, 2.0, True, LOOP_R),
    "T3": Group(3, "T3_CRADLE", "T3CRADLE", "Lower cradle rails L/R incl. rear bend", 28.0, 1.8, True, LOOP_R),
    "T4": Group(4, "T4_UPRIGHT", "T4UPRGHT", "Rear uprights L/R (swingarm pivot) incl. top bend", 28.0, 2.5, True, LOOP_R),
    "T5": Group(5, "T5_SEATRAIL", "T5SEATRL", "Seat rails L/R", 28.0, 1.6, True, LOOP_R),
    "T6": Group(6, "T6_STAY", "T6STAY", "Rear subframe stays L/R", 19.0, 1.5, True),
    "H0": Group(7, "H0_HEADSTOCK", "H0HEADST", "Steering head (fixed)", 54.0, 6.0, False),
    "X1": Group(8, "X1_CROSS", "X1CROSS", "Cross members: front, lower, top, tail (fixed)", 22.0, 1.6, False),
    "X2": Group(9, "X2_PIVOTTUBE", "X2PIVOT", "Swingarm pivot cross tube (fixed)", 30.0, 3.0, False),
}

DOE_RANGE = 0.25      # +/- fraction of baseline thickness
GAUGE_STEP = 0.1      # mm

# ----------------------------------------------------------------------------
# 2. Hardpoints (generic proportions)
# ----------------------------------------------------------------------------
WHEELBASE = 1400.0
WHEEL_R = 310.0
RAKE = math.radians(26.0)
TRAIL = 100.0
AX = np.array([math.sin(RAKE), 0.0, math.cos(RAKE)])   # steering axis, pointing up/back
AX0 = np.array([-TRAIL, 0.0, 0.0])                      # axis meets ground ahead of contact patch


def on_axis(z: float) -> np.ndarray:
    """Point on the steering axis at height z."""
    s = z / AX[2]
    return AX0 + s * AX


def lerp(a, b, t):
    return np.asarray(a, float) + t * (np.asarray(b, float) - np.asarray(a, float))


HS_BOT = on_axis(760.0)
HS_TOP = HS_BOT + 150.0 * AX
BB_START = on_axis(880.8)


def side_points(s: int) -> dict:
    """Loop D->B->L->U->S for side s (+1 right, -1 left)."""
    D = np.array([on_axis(772.0)[0], 28.0 * s, 772.0])
    B = np.array([440.0, 110.0 * s, 330.0])
    L = np.array([900.0, 125.0 * s, 290.0])
    U = np.array([850.0, 125.0 * s, 800.0])
    S = np.array([1300.0, 95.0 * s, 870.0])
    return dict(D=D, B=B, L=L, U=U, S=S)


def upright_at_z(p: dict, z: float) -> np.ndarray:
    t = (p["U"][2] - z) / (p["U"][2] - p["L"][2])
    return lerp(p["U"], p["L"], t)


def seatrail_at_x(p: dict, x: float) -> np.ndarray:
    t = (x - p["U"][0]) / (p["S"][0] - p["U"][0])
    return lerp(p["U"], p["S"], t)


R_FILLET = {"B": 90.0, "L": 70.0, "U": 60.0}

# ----------------------------------------------------------------------------
# 3. Centreline primitives with a transported cross-section frame
# ----------------------------------------------------------------------------
def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def rot(axis, ang):
    """Rotation matrix about unit axis by ang (Rodrigues)."""
    k = unit(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


@dataclass
class Seg:
    group: str
    name: str
    kind: str                     # "line" | "arc"
    p0: np.ndarray
    p1: np.ndarray
    e1: np.ndarray                # section frame at start (seam direction)
    e2: np.ndarray
    # arc only
    centre: np.ndarray | None = None
    k: np.ndarray | None = None
    theta: float = 0.0
    R: float = 0.0

    @property
    def length(self) -> float:
        return self.R * self.theta if self.kind == "arc" else float(np.linalg.norm(self.p1 - self.p0))


def initial_frame(d):
    ref = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = unit(ref - (ref @ d) * d)
    e2 = np.cross(d, e1)
    return e1, e2


def build_path(points, fillets, groups, names):
    """
    points:  list of N vertices
    fillets: list of N-2 fillet radii (interior vertices)
    groups:  list of group keys for the 2N-3 primitives (line, arc, line, arc, ..., line)
    names:   same length, primitive names
    Returns list[Seg] with the section frame transported along the path.
    """
    P = [np.asarray(p, float) for p in points]
    n = len(P)
    # tangent points
    starts, ends, arcs = [P[0]], [], []
    for i in range(1, n - 1):
        din, dout = unit(P[i] - P[i - 1]), unit(P[i + 1] - P[i])
        th = math.acos(np.clip(din @ dout, -1, 1))
        R = fillets[i - 1]
        T = R * math.tan(th / 2)
        A, Bp = P[i] - T * din, P[i] + T * dout
        k = unit(np.cross(din, dout))
        nin = unit(dout - (dout @ din) * din)
        O = A + R * nin
        ends.append(A)
        arcs.append((A, Bp, O, k, th, R))
        starts.append(Bp)
    ends.append(P[-1])

    segs = []
    d0 = unit(ends[0] - starts[0])
    e1, e2 = initial_frame(d0)
    gi = 0
    for j in range(n - 1):
        a, b = starts[j], ends[j]
        segs.append(Seg(groups[gi], names[gi], "line", a, b, e1.copy(), e2.copy()))
        gi += 1
        if j < len(arcs):
            A, Bp, O, k, th, R = arcs[j]
            segs.append(Seg(groups[gi], names[gi], "arc", A, Bp, e1.copy(), e2.copy(),
                            centre=O, k=k, theta=th, R=R))
            gi += 1
            M = rot(k, th)
            e1, e2 = M @ e1, M @ e2
    return segs


def line_seg(group, name, a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    e1, e2 = initial_frame(unit(b - a))
    return Seg(group, name, "line", a, b, e1, e2)


def build_frame() -> list[Seg]:
    segs = [
        line_seg("H0", "headstock", HS_BOT, HS_TOP),
    ]
    sides = {}
    for s, tag in ((+1, "R"), (-1, "L")):
        p = side_points(s)
        sides[tag] = p
        segs += build_path(
            [p["D"], p["B"], p["L"], p["U"], p["S"]],
            [R_FILLET["B"], R_FILLET["L"], R_FILLET["U"]],
            ["T2", "T2", "T3", "T3", "T4", "T4", "T5"],
            [f"down_{tag}", f"bendB_{tag}", f"cradle_{tag}", f"bendL_{tag}",
             f"upright_{tag}", f"bendU_{tag}", f"seatrail_{tag}"],
        )
        segs.append(line_seg("T6", f"stay_{tag}", upright_at_z(p, 500.0), seatrail_at_x(p, 1150.0)))

    R, L = sides["R"], sides["L"]
    ctop_R, ctop_L = upright_at_z(R, 720.0), upright_at_z(L, 720.0)
    segs.append(line_seg("T1", "backbone", BB_START, 0.5 * (ctop_R + ctop_L)))
    segs.append(line_seg("X1", "cross_front", lerp(L["D"], L["B"], 0.5), lerp(R["D"], R["B"], 0.5)))
    segs.append(line_seg("X1", "cross_lower", lerp(L["B"], L["L"], 0.739), lerp(R["B"], R["L"], 0.739)))
    segs.append(line_seg("X1", "cross_top", ctop_L, ctop_R))
    segs.append(line_seg("X1", "cross_tail", L["S"], R["S"]))
    segs.append(line_seg("X2", "pivot_tube", upright_at_z(L, 420.0), upright_at_z(R, 420.0)))
    return segs, sides


# ----------------------------------------------------------------------------
# 4. NURBS construction
# ----------------------------------------------------------------------------
W45 = math.sqrt(0.5)
CIRCLE_XY = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0)]
CIRCLE_W = [1, W45, 1, W45, 1, W45, 1, W45, 1]
CIRCLE_KNOTS = [0, 0, 0, .25, .25, .5, .5, .75, .75, 1, 1, 1]


@dataclass
class Nurbs:
    ku: list
    kv: list
    du: int
    dv: int
    W: np.ndarray        # (nu, nv)
    P: np.ndarray        # (nu, nv, 3)
    closed_u: bool = True


def tube_surface(seg: Seg, r: float) -> Nurbs:
    gen = [seg.p0 + r * (cx * seg.e1 + cy * seg.e2) for cx, cy in CIRCLE_XY]
    if seg.kind == "line":
        d = seg.p1 - seg.p0
        P = np.array([[g, g + d] for g in gen])
        W = np.array([[w, w] for w in CIRCLE_W])
        return Nurbs(CIRCLE_KNOTS, [0, 0, 1, 1], 2, 1, W, P)

    # torus section: revolve generatrix about axis k through centre
    nspan = max(1, math.ceil(seg.theta / (math.pi / 2) - 1e-9))
    a = seg.theta / nspan
    kv = [0, 0, 0]
    for i in range(1, nspan):
        kv += [i / nspan, i / nspan]
    kv += [1, 1, 1]
    O, k = seg.centre, seg.k
    P = np.zeros((9, 2 * nspan + 1, 3))
    W = np.zeros((9, 2 * nspan + 1))
    for i, (g, w) in enumerate(zip(gen, CIRCLE_W)):
        h = (g - O) @ k
        rho = (g - O) - h * k
        base = O + h * k
        for s in range(nspan):
            r0 = rot(k, s * a) @ rho
            r2 = rot(k, (s + 1) * a) @ rho
            mid = (r0 + r2) / (2 * math.cos(a / 2) ** 2)
            P[i, 2 * s] = base + r0
            P[i, 2 * s + 1] = base + mid
            P[i, 2 * s + 2] = base + r2
            W[i, 2 * s] = w
            W[i, 2 * s + 1] = w * math.cos(a / 2)
            W[i, 2 * s + 2] = w
    return Nurbs(CIRCLE_KNOTS, kv, 2, 2, W, P)


def arc_curve(seg: Seg):
    """Rational quadratic centreline arc: (knots, weights, points)."""
    nspan = max(1, math.ceil(seg.theta / (math.pi / 2) - 1e-9))
    a = seg.theta / nspan
    rho = seg.p0 - seg.centre
    knots = [0, 0, 0]
    for i in range(1, nspan):
        knots += [i / nspan, i / nspan]
    knots += [1, 1, 1]
    pts, ws = [], []
    for s in range(nspan):
        r0 = rot(seg.k, s * a) @ rho
        r2 = rot(seg.k, (s + 1) * a) @ rho
        if s == 0:
            pts.append(seg.centre + r0); ws.append(1.0)
        pts.append(seg.centre + (r0 + r2) / (2 * math.cos(a / 2) ** 2)); ws.append(math.cos(a / 2))
        pts.append(seg.centre + r2); ws.append(1.0)
    return knots, ws, np.array(pts)


# ----------------------------------------------------------------------------
# 5. NURBS evaluation (for self-checks and preview)
# ----------------------------------------------------------------------------
def basis(knots, deg, u):
    knots = np.asarray(knots, float)
    n = len(knots) - deg - 1
    u = min(max(u, knots[deg]), knots[n] - 1e-12)
    N = np.array([1.0 if knots[i] <= u < knots[i + 1] else 0.0 for i in range(len(knots) - 1)])
    for p in range(1, deg + 1):
        Nn = np.zeros(len(knots) - p - 1)
        for i in range(len(Nn)):
            a = 0.0 if knots[i + p] == knots[i] else (u - knots[i]) / (knots[i + p] - knots[i]) * N[i]
            b = 0.0 if knots[i + p + 1] == knots[i + 1] else (knots[i + p + 1] - u) / (knots[i + p + 1] - knots[i + 1]) * N[i + 1]
            Nn[i] = a + b
        N = Nn
    return N[:n]


def eval_surface(s: Nurbs, u, v):
    Nu, Nv = basis(s.ku, s.du, u), basis(s.kv, s.dv, v)
    wsum = Nu @ s.W @ Nv
    num = np.einsum("i,j,ij,ijk->k", Nu, Nv, s.W, s.P)
    return num / wsum


# ----------------------------------------------------------------------------
# 6. IGES writer (5.3, mm)
# ----------------------------------------------------------------------------
def fnum(x) -> str:
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    s = f"{float(x):.9f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def hstr(s: str) -> str:
    return f"{len(s)}H{s}"


class IgesWriter:
    def __init__(self, filename: str):
        self.filename = filename
        self.entities = []   # (type, params, level, label, subscript, form)

    def add(self, etype, params, level, label, sub, form=0):
        self.entities.append((etype, params, level, label, sub, form))

    def add_surface(self, s: Nurbs, level, label, sub):
        nu, nv = s.W.shape
        params = [128, nu - 1, nv - 1, s.du, s.dv, 1 if s.closed_u else 0, 0, 0, 0, 0]
        params += list(s.ku) + list(s.kv)
        params += [s.W[i, j] for j in range(nv) for i in range(nu)]
        for j in range(nv):
            for i in range(nu):
                params += list(s.P[i, j])
        params += [0.0, 1.0, 0.0, 1.0]
        self.add(128, params, level, label, sub)

    def add_line(self, a, b, level, label, sub):
        self.add(110, [110, *a, *b], level, label, sub)

    def add_arc(self, knots, ws, pts, normal, level, label, sub):
        K = len(ws) - 1
        params = [126, K, 2, 1, 0, 0, 0] + list(knots) + list(ws)
        for p in pts:
            params += list(p)
        params += [0.0, 1.0, *normal]
        self.add(126, params, level, label, sub)

    @staticmethod
    def _wrap(tokens, width):
        lines, cur = [], ""
        for i, tok in enumerate(tokens):
            piece = tok + ("," if i < len(tokens) - 1 else ";")
            if len(cur) + len(piece) > width:
                lines.append(cur)
                cur = ""
            cur += piece
        if cur:
            lines.append(cur)
        return lines

    def write(self, path: Path, author="A. Chettiar", org="Portfolio"):
        start = [
            "Generic double-cradle motorcycle frame: tube mid-surfaces (NURBS).",
            "Generated by frame_generator.py. Units mm. X rear, Y right, Z up.",
        ]
        now = datetime(2026, 11, 28, 16, 0, 0).strftime("%Y%m%d.%H%M%S")
        g = ["1H,", "1H;", hstr("psd-chassis-surrogate"), hstr(self.filename),
             hstr("frame_generator.py"), hstr("1.0"), "32", "38", "6", "308", "15",
             hstr("psd-chassis-surrogate"), "1.0", "2", hstr("MM"), "1", "1.0",
             hstr(now), "0.001", "2000.0", hstr(author), hstr(org), "11", "0", hstr(now)]
        glines = self._wrap(g, 72)

        dlines, plines = [], []
        pptr = 1
        for idx, (etype, params, level, label, sub, form) in enumerate(self.entities):
            de_seq = 2 * idx + 1
            toks = [fnum(x) if not isinstance(x, str) else x for x in params]
            body = self._wrap(toks, 64)
            for ln in body:
                plines.append(f"{ln:<64}{de_seq:>8d}")
            nlines = len(body)
            status = "00000000"
            d1 = f"{etype:>8d}{pptr:>8d}{0:>8d}{0:>8d}{level:>8d}{0:>8d}{0:>8d}{0:>8d}{status:>8}"
            d2 = f"{etype:>8d}{0:>8d}{0:>8d}{nlines:>8d}{form:>8d}{'':>8}{'':>8}{label[:8]:>8}{sub:>8d}"
            dlines += [d1, d2]
            pptr += nlines

        out = []
        for i, s in enumerate(start, 1):
            out.append(f"{s:<72}S{i:>7d}")
        for i, s in enumerate(glines, 1):
            out.append(f"{s:<72}G{i:>7d}")
        for i, s in enumerate(dlines, 1):
            out.append(f"{s:<72}D{i:>7d}")
        for i, s in enumerate(plines, 1):
            out.append(f"{s:<72}P{i:>7d}")
        term = f"S{len(start):>7d}G{len(glines):>7d}D{len(dlines):>7d}P{len(plines):>7d}"
        out.append(f"{term:<72}T{1:>7d}")
        for ln in out:
            assert len(ln) == 80, (len(ln), ln)
        path.write_text("\r\n".join(out) + "\r\n", encoding="ascii")


# ----------------------------------------------------------------------------
# 7. Main
# ----------------------------------------------------------------------------
def snap(x):
    return round(round(x / GAUGE_STEP) * GAUGE_STEP, 3)


def main():
    OUT.mkdir(exist_ok=True)
    segs, sides = build_frame()

    surfaces = []
    for seg in segs:
        grp = GROUPS[seg.group]
        surfaces.append((seg, tube_surface(seg, grp.r_mid)))

    # --- self-checks: every sampled point lies on its tube; joints are shared edges
    max_err = 0.0
    for seg, s in surfaces:
        r = GROUPS[seg.group].r_mid
        for u in np.linspace(0, 1, 17):
            for v in np.linspace(0, 1, 9):
                p = eval_surface(s, u, v)
                if seg.kind == "line":
                    d = unit(seg.p1 - seg.p0)
                    q = p - seg.p0
                    dist = np.linalg.norm(q - (q @ d) * d)
                else:
                    q = p - seg.centre
                    h = q @ seg.k
                    rho = np.linalg.norm(q - h * seg.k)
                    dist = math.hypot(rho - seg.R, h)
                max_err = max(max_err, abs(dist - r))
    joint_err = 0.0
    for (sa, a), (sb, b) in zip(surfaces, surfaces[1:]):
        if np.allclose(sa.p1, sb.p0, atol=1e-6):
            for u in np.linspace(0, 1, 13):
                joint_err = max(joint_err, np.linalg.norm(eval_surface(a, u, 1) - eval_surface(b, u, 0)))
    print(f"max radial error on surfaces : {max_err:.2e} mm")
    print(f"max gap at bend/tube joints  : {joint_err:.2e} mm")
    assert max_err < 1e-6 and joint_err < 1e-6

    # --- IGES: all-in-one, per group, centrelines
    all_w = IgesWriter("frame_all.igs")
    per = {k: IgesWriter(f"{g.key}.igs") for k, g in GROUPS.items()}
    cl = IgesWriter("centerlines.igs")
    for n, (seg, s) in enumerate(surfaces, 1):
        g = GROUPS[seg.group]
        all_w.add_surface(s, g.gid, g.label, n)
        per[seg.group].add_surface(s, g.gid, g.label, n)
        if seg.kind == "line":
            cl.add_line(seg.p0, seg.p1, g.gid, g.label, n)
        else:
            kn, ws, pts = arc_curve(seg)
            cl.add_arc(kn, ws, pts, seg.k, g.gid, g.label, n)
    all_w.write(OUT / "frame_all.igs")
    cl.write(OUT / "centerlines.igs")
    for k, w in per.items():
        w.write(OUT / f"{GROUPS[k].key}.igs")

    # --- tube table with lengths, areas, masses
    rho_steel = 7.85e-6  # kg/mm^3
    stats = {k: dict(length=0.0, area=0.0, nseg=0) for k in GROUPS}
    for seg, _ in surfaces:
        g = GROUPS[seg.group]
        stats[seg.group]["length"] += seg.length
        stats[seg.group]["area"] += 2 * math.pi * g.r_mid * seg.length   # exact for torus (Pappus) too
        stats[seg.group]["nseg"] += 1
    total_mass = 0.0
    with open(OUT / "tube_groups.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["group", "component", "iges_level", "description", "design_variable",
                     "OD_mm", "t_baseline_mm", "r_mid_mm", "t_min_mm", "t_max_mm", "gauge_step_mm",
                     "centreline_length_mm", "midsurface_area_mm2", "approx_mass_kg", "surfaces"])
        for k, g in GROUPS.items():
            st = stats[k]
            m = st["area"] * g.t * rho_steel
            total_mass += m
            tmin = snap(g.t * (1 - DOE_RANGE)) if g.design else g.t
            tmax = snap(g.t * (1 + DOE_RANGE)) if g.design else g.t
            wr.writerow([k, g.key, g.gid, g.desc, "yes" if g.design else "no (fixed)",
                         g.od, g.t, round(g.r_mid, 3), tmin, tmax, GAUGE_STEP if g.design else "",
                         round(st["length"], 1), round(st["area"], 0), round(m, 3), st["nseg"]])
    print(f"approx. bare-tube frame mass : {total_mass:.2f} kg (overlaps at joints not trimmed)")

    # --- hardpoints
    R, L = sides["R"], sides["L"]
    hp = [
        ("FRONT_AXLE", (0.0, 0.0, WHEEL_R), "front wheel spindle centre"),
        ("REAR_AXLE", (WHEELBASE, 0.0, WHEEL_R), "rear wheel spindle centre"),
        ("STEER_AXIS_BOT", tuple(HS_BOT), "steering axis, lower headstock end (lower bearing)"),
        ("STEER_AXIS_TOP", tuple(HS_TOP), "steering axis, upper headstock end (upper bearing)"),
    ]
    for tag, p in (("R", R), ("L", L)):
        hp += [
            (f"SWINGARM_PIVOT_{tag}", tuple(upright_at_z(p, 420.0)), "swingarm pivot on rear upright"),
            (f"SHOCK_TOP_{tag}", tuple(seatrail_at_x(p, 1150.0)), "twin rear shock upper mount (stay/seat-rail node)"),
            (f"SHOCK_BOTTOM_{tag}", (1330.0, 110.0 * (1 if tag == "R" else -1), 330.0), "rear shock lower mount on swingarm"),
            (f"ENG_MOUNT_FRONT_{tag}", tuple(lerp(p["D"], p["B"], 0.8)), "engine front mount on down tube"),
            (f"ENG_MOUNT_LOWER_{tag}", tuple(lerp(p["B"], p["L"], 0.5)), "engine lower mount on cradle rail"),
            (f"ENG_MOUNT_REAR_{tag}", tuple(upright_at_z(p, 600.0)), "engine rear mount on rear upright"),
            (f"TOPBOX_MOUNT_{tag}", tuple(p["S"]), "top box / tail mount at seat-rail end"),
        ]
    bb_end = 0.5 * (upright_at_z(R, 720.0) + upright_at_z(L, 720.0))
    hp.append(("ENG_MOUNT_TOP", tuple(lerp(BB_START, bb_end, 0.6)), "engine top hanger on backbone"))
    with open(OUT / "hardpoints.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["name", "X_mm", "Y_mm", "Z_mm", "description"])
        for name, p, d in hp:
            wr.writerow([name, *[round(float(c), 2) for c in p], d])

    # --- generic lumped masses (assumptions, worst-case loaded: rider + pillion + top box)
    masses = [
        ("ENGINE_GEARBOX", 55.0, (640, 0, 480), "RBE3 to all ENG_MOUNT_* points"),
        ("FUEL_TANK_FULL", 15.0, (560, 0, 930), "RBE3 to backbone"),
        ("BATTERY_ELECTRICS", 5.0, (1050, 0, 700), "RBE3 to seat rails"),
        ("RIDER", 75.0, (930, 0, 1050), "RBE3 to seat rails (seat) + footrest points if modelled"),
        ("PILLION", 75.0, (1180, 0, 1100), "RBE3 to rear seat rails"),
        ("TOP_BOX_LOADED", 10.0, (1420, 0, 1050), "RBE3 to TOPBOX_MOUNT_L/R"),
    ]
    with open(OUT / "lumped_masses.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["name", "mass_kg", "COG_X_mm", "COG_Y_mm", "COG_Z_mm", "suggested_connection"])
        for name, m, c, conn in masses:
            wr.writerow([name, m, *c, conn])

    # --- preview
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colours = {"T1": "#1f77b4", "T2": "#ff7f0e", "T3": "#2ca02c", "T4": "#d62728",
               "T5": "#9467bd", "T6": "#8c564b", "H0": "#7f7f7f", "X1": "#bcbd22", "X2": "#17becf"}
    fig = plt.figure(figsize=(14, 6.5))
    views = [(28, -128, "3/4 rear view"), (0, -90, "side view (from right)")]
    for vi, (el, az, title) in enumerate(views, 1):
        ax = fig.add_subplot(1, 2, vi, projection="3d")
        for seg, s in surfaces:
            nu, nv = 25, 12 if seg.kind == "arc" else 2
            X = np.array([[eval_surface(s, u, v) for v in np.linspace(0, 1, nv)] for u in np.linspace(0, 1, nu)])
            ax.plot_surface(X[..., 0], X[..., 1], X[..., 2], color=colours[seg.group],
                            linewidth=0, antialiased=True, shade=True)
        for name, p, _ in hp:
            if name.startswith(("FRONT_AXLE", "REAR_AXLE", "SWINGARM", "STEER")):
                ax.scatter(*p, color="k", s=12)
        ax.set_box_aspect((1500, 1000, 1000))
        ax.set_xlim(-50, 1450); ax.set_ylim(-500, 500); ax.set_zlim(0, 1000)
        ax.view_init(el, az)
        ax.set_title(title)
        ax.set_xlabel("X rear (mm)"); ax.set_ylabel("Y right"); ax.set_zlabel("Z up")
    handles = [plt.Line2D([0], [0], color=colours[k], lw=6, label=f"{k} {g.key}") for k, g in GROUPS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9, frameon=False)
    fig.suptitle("Generic double-cradle frame: tube mid-surfaces (6 design groups + fixed parts)")
    fig.tight_layout(rect=(0, 0.08, 1, 0.95))
    fig.savefig(OUT / "preview.png", dpi=130)
    print("wrote", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
