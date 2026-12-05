"""Figure 2: surrogate model comparison (leave-one-out), GP parity, FE verification of optimised designs."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import figlib as F

S = "/home/claude/psd/surrogate/out/"
met = pd.read_csv(S + "loo_metrics.csv")
pred = pd.read_csv(S + "loo_predictions.csv")
ver = pd.read_csv(S + "verification_table.csv")
MODELS = [("MLS", "Moving least squares"), ("RSM", "Quadratic response surf."), ("RBF", "Radial basis functions"),
          ("GP", "Gaussian process")]
TGT = [("rh_cradle", "RH cradle"), ("lh_cradle", "LH cradle"), ("cross_4", "Cross 4"), ("min_life", "Frame min.")]

fig = plt.figure(figsize=(16, 6.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.28)

# ---- (a) metrics table
ax = fig.add_subplot(gs[0]); ax.axis("off")
ax.set_title("a  Surrogate accuracy, leave-one-out on 101 FE runs", fontsize=13)
col_lab = ["Model"] + [t for _, t in TGT]
rows = []
for m, name in MODELS:
    r = [name]
    for t, _ in TGT:
        x = met[(met.target == t) & (met.model == m)].iloc[0]
        r.append(f"{x.R2:.3f}\n×{10 ** x.RMSE:.2f}")
    rows.append(r)
tb = ax.table(cellText=rows, colLabels=col_lab, loc="upper left", cellLoc="center", colLoc="center",
              colWidths=[0.36, 0.16, 0.16, 0.16, 0.16], bbox=[0, 0.30, 1, 0.62])
tb.auto_set_font_size(False); tb.set_fontsize(11)
for (i, j), c in tb.get_celld().items():
    c.set_edgecolor(F.RULE); c.set_linewidth(0.8)
    if i == 0:
        c.set_text_props(weight="bold", color=F.INK); c.set_facecolor("#f3f5f6")
    if j == 0 and i > 0:
        c.set_text_props(ha="left"); c._loc = "left"
    if i == len(rows):
        c.set_facecolor("#e4f1f4"); c.set_text_props(weight="bold", color=F.DATA)
ax.text(0, 0.24, "Each cell: R² of log-scale fatigue life, and the typical life error as a factor\n"
        "(×1.15 means a typical left-out prediction is within 15 % of the FE life).\n"
        "Each run is predicted by a model that never saw it. The Gaussian process (highlighted)\n"
        "is used for optimisation; its predictive σ sets a 2σ safety margin.",
        transform=ax.transAxes, fontsize=10.5, color=F.INK2, va="top", linespacing=1.4)

# ---- (b) parity, GP, frame minimum life in laps
ax = fig.add_subplot(gs[1])
fe = 4 * 10 ** pred["min_life_FE"]; gp = 4 * 10 ** pred["min_life_GP"]
lo, hi = 8, 1e6
ax.fill_between([lo, hi], [lo / 1.5, hi / 1.5], [lo * 1.5, hi * 1.5], color="#e4f1f4", lw=0)
ax.plot([lo, hi], [lo, hi], color=F.REF, lw=1)
ax.scatter(fe, gp, s=30, color=F.DATA, edgecolor="white", linewidth=0.8, zorder=3)
ax.axvline(100, color=F.INK2, lw=0.8, ls="--"); ax.axhline(100, color=F.INK2, lw=0.8, ls="--")
ax.text(110, 3e5, "target\n100 laps", fontsize=9.5, color=F.INK2)
ax.text(2e4, 1.1e4, "±50 %", fontsize=9.5, color=F.DATA)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
ax.set_xlabel("FE fatigue life, laps"); ax.set_ylabel("Gaussian process, left-out prediction, laps")
r2 = met[(met.target == "min_life") & (met.model == "GP")].R2.iloc[0]
ax.set_title(f"b  Frame minimum life, 101 runs (R² {r2:.3f})", fontsize=13)

# ---- (c) FE verification of optimised designs
ax = fig.add_subplot(gs[2])
v = ver.sort_values("mass_kg").reset_index(drop=True)
y = np.arange(len(v))[::-1]
for yi, r in zip(y, v.itertuples()):
    ax.plot([r.pred_lower_bound_laps, r.pred_life_laps], [yi + 0.12] * 2, color=F.REF, lw=2)
    ax.scatter(r.pred_life_laps, yi + 0.12, s=60, marker="o", facecolor="white", edgecolor=F.INK2, lw=1.5, zorder=3)
    ax.scatter(r.fe_life_laps, yi - 0.12, s=70, marker="D", color=F.DATA, zorder=3)
    ax.text(1.03, yi, f"{r.error_pct:+.0f} %", va="center", fontsize=10.5, color=F.INK,
            transform=ax.get_yaxis_transform())
ax.axvline(100, color=F.INK2, lw=0.8, ls="--")
ax.set_xscale("log"); ax.set_xlim(60, 2e4); ax.set_ylim(-0.6, len(v) - 0.4)
ax.set_yticks(y, [f"{r.mass_kg:.2f} kg\ncradle {r.P1_cradle:.1f} mm" for r in v.itertuples()])
ax.set_xlabel("Fatigue life, laps")
ax.scatter([], [], s=60, facecolor="white", edgecolor=F.INK2, label="surrogate prediction (bar: 2σ lower bound)")
ax.scatter([], [], s=70, marker="D", color=F.DATA, label="FE re-analysis")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.13), fontsize=10, ncol=1)
ax.grid(axis="y", visible=False)
ax.set_title("c  Optimised designs re-solved in FE", fontsize=13)
ax.text(1.03, len(v) - 0.45, "prediction\nerror", fontsize=9, color=F.INK2, transform=ax.get_yaxis_transform(), va="bottom")
fig.savefig(F.OUT / "fig2_surrogate.png")
print("ok")
