"""Figure 1: frame model with design variables (left), fatigue life before (top right) and after optimisation."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import figlib as F

grids, elems = F.read_mesh()
used = {n for _, _, c in elems for n in c}
grids = {k: v for k, v in grids.items() if k in used}
AZ, EL = -40, 25
BASE = {v: 2.0 for v, _, _ in F.VARS}
OPT = {"P1": 1.6, "P2": 1.2, "P3": 1.2, "P4": 1.2, "P5": 1.2, "P6": 1.2, "P7": 1.2}
HOT = (892.3, 123.3, 498.7)            # hot-spot element centroid (RH cradle at the support-stay joint)

pid_var = {p: k for k, (_, _, pids) in enumerate(F.VARS) for p in pids}
cols = [F.CAT[pid_var[p]] if p in pid_var else F.FIXED for _, p, _ in elems]

# sequential blue ramp (dataviz reference steps 700 -> 100), dark = short life
ramp = ["#0e3d7e", "#1757ac", "#2370cd", "#338ced", "#6aabf1", "#9dc8f7", "#cce3fd"]
cmap = LinearSegmentedColormap.from_list("life", ramp)
NODMG = "#eef1f4"
norm = LogNorm(vmin=100, vmax=1e5)


def life_colors(log):
    L = F.element_lives(log)
    out = []
    for eid, _, _ in elems:
        laps = 4 * L[eid] if eid in L else None
        out.append(NODMG if laps is None or laps >= 1e7 else cmap(norm(np.clip(laps, 100, 1e5))))
    return out, 4 * min(L.values())


fig = plt.figure(figsize=(16, 8.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1], hspace=0.12, wspace=0.04)
axL = fig.add_subplot(gs[:, 0])
R = F.render(axL, grids, elems, cols, azim=AZ, elev=EL)

# leader-line labels: anchor on the tube (element nearest a target point), text placed around the frame
Q = {}
for (eid, pid, conn) in elems:
    if pid in pid_var:
        Q.setdefault(pid_var[pid], []).append(F.project(R, np.mean([grids[n] for n in conn], 0))[:2])
targets = {0: (330, 140), 1: (777, 334), 2: (464, 557), 3: (274, 402), 4: (597, 60), 5: (658, 420), 6: (680, 140)}
labels = {0: (-40, 70, "right"), 1: (1120, 430, "left"), 2: (330, 790, "right"), 3: (-40, 470, "right"),
          4: (1120, 90, "left"), 5: (930, 650, "left"), 6: (1120, 260, "left")}
for k, (v, name, _) in enumerate(F.VARS):
    pts = np.array(Q[k]); c = pts[np.argmin(((pts - np.array(targets[k])) ** 2).sum(1))]
    tx, ty, ha = labels[k]
    axL.annotate(f"{v}  {name}\n{BASE[v]:.1f} mm \u2192 {OPT[v]:.1f} mm", xy=c, xytext=(tx, ty),
                 fontsize=10.5, ha=ha, va="center", color=F.INK, linespacing=1.3,
                 arrowprops=dict(arrowstyle="-", color=F.CAT[k], lw=1.4, shrinkA=0, shrinkB=0),
                 bbox=dict(boxstyle="square,pad=0.3", fc="white", ec=F.CAT[k], lw=1.3))
for pt, lab, off in (((54.5, 0, 316.7), "front axle input", (-40, -55)), ((1304.5, 0, 316.7), "rear axle input", (40, -40))):
    q = F.project(R, pt)
    axL.plot(q[0], q[1], marker="o", ms=8, mfc="white", mec=F.INK, mew=1.5, zorder=5)
    axL.annotate(lab, q[:2], (q[0] + off[0], q[1] + off[1]), ha="left" if off[0] > 0 else "right", va="center", fontsize=9.5, color=F.INK2,
                 arrowprops=dict(arrowstyle="-", color=F.INK2, lw=0.9))
axL.set_xlim(-330, 1430); axL.set_ylim(-140, 820)
axL.text(0.0, -0.01, "Grey: fixed parts (head stock, support tube 5, weld seams). Shell mesh, about 55,700 elements.\n"
         "Road input: vertical and fore-aft acceleration at each axle (4 channels).",
         transform=axL.transAxes, fontsize=9.5, color=F.INK2, va="top")
axL.set_title("")
fig.text(0.125, 0.93, "Frame model and design variables: wall thickness per tube group, baseline \u2192 optimum",
         fontsize=14, fontweight="bold", color=F.INK)

for row, (log, title, mass) in enumerate((
        (F.U / "analysis/doe/runs/run_000/fatigue.log", "Before: all design tubes 2.0 mm", 7.14),
        (F.U / "analysis/doe/runs/run_201/fatigue.log", "After optimisation: cradle 1.6 mm, other tubes 1.2 mm", 5.21))):
    ax = fig.add_subplot(gs[row, 1])
    lc, minlaps = life_colors(log)
    R2 = F.render(ax, grids, elems, lc, azim=AZ, elev=EL)
    h = F.project(R2, HOT)
    ax.plot(h[0], h[1], marker="o", ms=13, mfc="none", mec="#c2410c", mew=2)
    ax.annotate(f"hot spot: {minlaps:,.0f} laps", h[:2], (h[0] + 160, h[1] - 140), fontsize=10.5,
                color=F.INK, arrowprops=dict(arrowstyle="-", color="#c2410c", lw=1.3))
    ax.set_title(title, fontsize=12.5)
    ax.text(0.99, 0.02, f"design-tube mass {mass:.2f} kg\nminimum life {minlaps:,.0f} laps (target 100)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.5, color=F.INK,
            bbox=dict(boxstyle="square,pad=0.35", fc="white", ec=F.RULE))
cax = fig.add_axes([0.915, 0.18, 0.009, 0.64])
sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
cb = fig.colorbar(sm, cax=cax, extend="both")
cb.set_label("Fatigue life, laps of rough pave (log scale)", fontsize=10.5)
cb.ax.tick_params(labelsize=9.5)
fig.text(0.915, 0.13, "light grey:\nno damage", fontsize=9, color=F.INK2)
fig.savefig(F.OUT / "fig1_model_life.png")
print("ok")
