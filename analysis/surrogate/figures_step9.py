"""Step 9 figures and table: optimum vs baseline, surrogate prediction vs FE verification, mass-life trade-off."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import surrogate as S
import optimize as O

OUT = S.OUT
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "figure.dpi": 150})

doe = pd.read_csv(S.HERE / "doe_results.csv")
ver = pd.read_csv(S.HERE / "verify_results.csv")
par = pd.read_csv(OUT / "pareto.csv")

# ---- verification table: surrogate prediction (mean, 2-sigma bound) vs FE
rows = []
for _, r in ver.iterrows():
    t = r[S.VARS].to_numpy(float)
    lb = O.life_bounds(t)
    mu = min(lb[k][0][0] for k in O.CON[:3])
    lo = min(lb[k][0][0] - O.K_SIGMA * lb[k][1][0] for k in O.CON[:3])
    rows.append({"run": int(r.run), **{v: r[v] for v in S.VARS}, "mass_kg": r.mass_design_tubes_kg,
                 "pred_life_laps": 4 * 10 ** mu, "pred_lower_bound_laps": 4 * 10 ** lo,
                 "fe_life_laps": r.min_life_laps, "error_pct": 100 * (4 * 10 ** mu / r.min_life_laps - 1),
                 "fe_worst_tube": "RH cradle" if r.worst_pid == 2 else f"PID {r.worst_pid}",
                 "meets_100_laps": bool(r.min_life_laps >= 100)})
vt = pd.DataFrame(rows)
vt.to_csv(OUT / "verification_table.csv", index=False)
print(vt.round(3).to_string(index=False))

base = doe[doe.run == 0].iloc[0]
opt = vt.iloc[0]
summary = {"baseline_mass_kg": float(base.mass_design_tubes_kg), "baseline_life_laps": float(base.min_life_laps),
           "optimum_mass_kg": float(opt.mass_kg), "optimum_fe_life_laps": float(opt.fe_life_laps),
           "optimum_pred_life_laps": float(opt.pred_life_laps),
           "mass_saving_pct": float(100 * (1 - opt.mass_kg / base.mass_design_tubes_kg)),
           "max_abs_prediction_error_pct": float(vt.error_pct.abs().max())}
(OUT / "step9_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))

# ---- 1. mass vs life: DOE cloud, surrogate front, FE-verified points
fig, ax = plt.subplots(figsize=(9, 5.2))
ok = doe.min_life_laps >= 100
ax.scatter(doe.mass_design_tubes_kg[~ok], doe.min_life_laps[~ok], s=22, facecolor="white", edgecolor="#999999",
           label="DOE run, below 100 laps")
ax.scatter(doe.mass_design_tubes_kg[ok], doe.min_life_laps[ok], s=22, color="#a8c9f2", edgecolor="white",
           linewidth=0.6, label="DOE run, meets 100 laps")
ax.plot(par.mass_kg, par.pred_min_life_laps, color=BLUE, lw=2, drawstyle="steps-post", label="GP surrogate front")
ax.scatter(vt.mass_kg, vt.fe_life_laps, s=70, marker="D", color=ORANGE, edgecolor="white", linewidth=1.2, zorder=5,
           label="Optimised designs, FE-verified")
ax.scatter([base.mass_design_tubes_kg], [base.min_life_laps], s=90, marker="s", color=INK, zorder=6,
           label="Baseline (all tubes 2.0 mm)")
ax.axhline(100, color=INK2, lw=0.9, ls="--")
ax.text(10.35, 115, "target 100 laps", color=INK2, fontsize=8.5, ha="right")
ax.annotate(f"optimum {opt.mass_kg:.2f} kg, {opt.fe_life_laps:.0f} laps (FE)",
            (opt.mass_kg, opt.fe_life_laps), (5.05, 1500), color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.annotate(f"baseline {base.mass_design_tubes_kg:.2f} kg, {base.min_life_laps:.0f} laps",
            (base.mass_design_tubes_kg, base.min_life_laps), (7.6, 60), color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.set_yscale("log")
ax.set_xlabel("Design-tube mass, kg")
ax.set_ylabel("Fatigue life, laps of rough pave (log scale)")
ax.set_title(f"The optimum clears the 100-lap target with {summary['mass_saving_pct']:.0f} % less tube mass than the baseline",
             loc="left", color=INK)
ax.legend(loc="lower right", fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT / "fig_mass_vs_life.png"); plt.close(fig)

# ---- 2. thickness: baseline vs optimum
fig, ax = plt.subplots(figsize=(8.5, 3.8))
x = np.arange(7); w = 0.38
ax.bar(x - w / 2, [2.0] * 7, w * 0.92, color="#bbbbbb", label="Baseline")
ax.bar(x + w / 2, [opt[v] for v in S.VARS], w * 0.92, color=BLUE, label="Optimum")
for xi, v in zip(x, S.VARS):
    ax.text(xi + w / 2, opt[v] + 0.04, f"{opt[v]:.1f}", ha="center", fontsize=8.5, color=INK2)
ax.set_xticks(x, [S.LABEL[v] for v in S.VARS])
ax.set_ylabel("Wall thickness, mm"); ax.set_ylim(0, 2.4)
ax.axhline(1.2, color=INK2, lw=0.8, ls=":", label="DOE lower bound, 1.2 mm")
ax.set_title("The optimiser keeps gauge only where life is earned: the cradle tubes", loc="left", color=INK)
ax.legend(loc="upper right", fontsize=9); ax.grid(axis="x", visible=False)
fig.tight_layout(); fig.savefig(OUT / "fig_thickness_opt.png"); plt.close(fig)

# ---- 3. surrogate vs FE on the verified designs
fig, ax = plt.subplots(figsize=(5.6, 5))
lo, hi = 50, 2e4
ax.plot([lo, hi], [lo, hi], color="#999999", lw=1)
ax.errorbar(vt.fe_life_laps, vt.pred_life_laps,
            yerr=[vt.pred_life_laps - vt.pred_lower_bound_laps, np.zeros(len(vt))], fmt="none", ecolor=BLUE,
            elinewidth=1, capsize=3)
ax.scatter(vt.fe_life_laps, vt.pred_life_laps, s=60, color=BLUE, edgecolor="white", zorder=3)
for _, r in vt.iterrows():
    ax.text(r.fe_life_laps * 1.12, r.pred_life_laps * 0.9, f"{r.mass_kg:.2f} kg  ({r.error_pct:+.0f} %)",
            fontsize=8.5, color=INK2, va="top")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
ax.set_xlabel("FE life, laps (OptiStruct + fe-safe)")
ax.set_ylabel("GP prediction, laps (bar = 2σ lower bound)")
ax.set_title("Optimised designs re-solved in FE", loc="left", color=INK)
fig.tight_layout(); fig.savefig(OUT / "fig_verification.png"); plt.close(fig)
print("step 9 figures written")
