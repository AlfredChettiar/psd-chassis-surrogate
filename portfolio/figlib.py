"""Shared helpers for the portfolio figures: mesh reading, element lives, projected shaded rendering, style."""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

U = Path(__file__).resolve().parents[1]       # repository root
OUT = Path(__file__).resolve().parent          # figures are written next to these scripts

# site palette (styles.css) + validated categorical slots (dataviz reference palette)
INK, INK2, INK3, RULE, DATA, REF = "#1a1f24", "#4b5560", "#5f6873", "#d3d8dd", "#0b6e85", "#8a939c"
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
FIXED = "#c9cfd5"

plt.rcParams.update({
    "font.family": "Liberation Sans Narrow", "font.size": 11, "axes.titlesize": 12.5, "axes.titleweight": "bold",
    "axes.edgecolor": "#b8bfc6", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": "#e6e9ec", "grid.linewidth": 0.8, "axes.axisbelow": True,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "figure.dpi": 150,
    "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.pad_inches": 0.15, "axes.titlelocation": "left"})

# design variables -> PSHELL ids, display names
VARS = [("P1", "Cradle tubes, RH + LH", [2, 4]), ("P2", "Cradle support tubes, RH + LH", [3, 5]),
        ("P3", "Spine tube", [6]), ("P4", "Cross tube 1", [7]), ("P5", "Cross tube 2", [8]),
        ("P6", "Cross tube 4", [9]), ("P7", "End cross tube 3", [11])]
FIXED_NAMES = {1: "Head stock", 10: "Support tube 5", 14: "Welds"}


def nas_real(s):
    s = s.strip()
    if not s:
        return 0.0
    m = re.match(r"^([+-]?[0-9.]+)([+-][0-9]+)$", s)
    if m and "e" not in s.lower():
        return float(m.group(1) + "e" + m.group(2))
    return float(s.replace("D", "E"))


def read_mesh(path=U / "analysis/doe/templates/template_psd5.fem"):
    grids, elems = {}, []
    for ln in open(path, errors="replace"):
        if ln.startswith("GRID") and not ln.startswith("GRID*"):
            gid = int(ln[8:16])
            grids[gid] = (nas_real(ln[24:32]), nas_real(ln[32:40]), nas_real(ln[40:48]))
        elif ln.startswith("CQUAD4"):
            elems.append((int(ln[8:16]), int(ln[16:24]), [int(ln[24 + 8 * k:32 + 8 * k]) for k in range(4)]))
        elif ln.startswith("CTRIA3"):
            elems.append((int(ln[8:16]), int(ln[16:24]), [int(ln[24 + 8 * k:32 + 8 * k]) for k in range(3)]))
    return grids, elems


def element_lives(log):
    """Minimum life (repeats) per element over both shell surfaces; elements not listed = no damage."""
    lives = {}
    for m in re.finditer(r"^\s*e(\d+)\.\d+:\d\s+([0-9.eE+-]+)\s", Path(log).read_text(errors="replace"), re.M):
        e, v = int(m.group(1)), float(m.group(2))
        if v > 0:
            lives[e] = min(v, lives.get(e, np.inf))
    return lives


def view_matrix(azim, elev):
    a, e = np.radians(azim), np.radians(elev)
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, np.cos(e), -np.sin(e)], [0, np.sin(e), np.cos(e)]])
    # model x = forward-ish, z = up; screen: X right, Y up, depth toward viewer
    base = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]])   # x->X, z->Y, y->-depth
    return Rx @ base @ Rz


def render(ax, grids, elems, colors, azim=-30, elev=18, light=(0.35, 0.55, 0.75), edge=None, lw=0.0):
    """Painter's-algorithm rendering of shell elements with Lambert shading. colors: list of RGB(A) per element."""
    ids = {g: i for i, g in enumerate(grids)}
    P = np.array(list(grids.values()))
    R = view_matrix(azim, elev)
    Q = P @ R.T
    polys, depth, shade = [], [], []
    L = np.array(light) / np.linalg.norm(light)
    for (eid, pid, conn) in elems:
        idx = [ids[c] for c in conn]
        v = Q[idx]
        n = np.cross(v[1] - v[0], v[2] - v[0])
        nn = np.linalg.norm(n)
        n = n / nn if nn > 0 else n
        shade.append(0.55 + 0.45 * abs(n @ L))
        polys.append(v[:, :2]); depth.append(v[:, 2].mean())
    order = np.argsort(depth)
    fc = np.array([matplotlib.colors.to_rgb(c) for c in colors])
    fc = np.clip(fc * np.array(shade)[:, None] ** 0.9 + (1 - np.array(shade)[:, None]) * 0.0, 0, 1)
    pc = PolyCollection([polys[i] for i in order], facecolors=fc[order], edgecolors=edge or "none",
                        linewidths=lw, antialiased=False)
    ax.add_collection(pc)
    xy = Q[:, :2]
    ax.set_xlim(xy[:, 0].min() - 20, xy[:, 0].max() + 20); ax.set_ylim(xy[:, 1].min() - 20, xy[:, 1].max() + 20)
    ax.set_aspect("equal"); ax.axis("off")
    return R


def project(R, xyz):
    return np.asarray(xyz) @ R.T
