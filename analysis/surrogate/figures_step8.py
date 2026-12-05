"""Step 8 figures: LOO parity, model comparison, Sobol sensitivity, one-at-a-time effects, mass shares."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import surrogate as S

OUT = S.OUT
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "figure.dpi": 150})
TNAME = {"rh_cradle": "RH cradle tube", "lh_cradle": "LH cradle tube", "cross_4": "Cross tube 4",
         "min_life": "Minimum over all tubes"}

pred = pd.read_csv(OUT / "loo_predictions.csv")
met = pd.read_csv(OUT / "loo_metrics.csv")
d, X, Y = S.load()
U = S.scale(X)

# ---------------------------------------------------------------- 1. LOO parity (GP vs MLS)
fig, axs = plt.subplots(2, 2, figsize=(9, 8.4))
for ax, t in zip(axs.flat, TNAME):
    fe = pred[f"{t}_FE"]
    lo, hi = fe.min() - 0.2, fe.max() + 0.2
    ax.plot([lo, hi], [lo, hi], color="#999999", lw=1, zorder=1)
    for m, c, mk in (("MLS", ORANGE, "o"), ("GP", BLUE, "o")):
        r = met[(met.target == t) & (met.model == m)].iloc[0]
        ax.scatter(fe, pred[f"{t}_{m}"], s=26, color=c, edgecolor="white", linewidth=0.8, zorder=3 if m == "GP" else 2,
                   label=f"{m}  (LOO R² {r.R2:.3f}, RMSE {r.RMSE:.3f} decades)")
    if t in ("rh_cradle", "lh_cradle", "min_life"):
        ax.axvline(np.log10(25), color=INK2, lw=0.8, ls="--")
        ax.text(np.log10(25) + 0.05, hi - 0.15, "100-lap target", color=INK2, fontsize=8.5, va="top")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_title(TNAME[t], loc="left", color=INK, fontsize=11)
    ax.set_xlabel("FE (OptiStruct + fe-safe) log₁₀ life, repeats")
    ax.set_ylabel("Surrogate, left-out prediction")
    ax.legend(loc="lower right", fontsize=8.5)
fig.suptitle("Leave-one-out check: every point is predicted by a model that never saw it (101 DOE runs)",
             x=0.02, ha="left", fontsize=12, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT / "fig_loo_parity.png"); plt.close(fig)

# ---------------------------------------------------------------- 2. model comparison (RMSE)
models = ["MLS", "RSM", "RBF", "GP"]
cols = [ORANGE, AQUA, YELLOW, BLUE]
fig, ax = plt.subplots(figsize=(8.5, 4))
x = np.arange(len(TNAME)); w = 0.19
for k, (m, c) in enumerate(zip(models, cols)):
    v = [met[(met.target == t) & (met.model == m)].RMSE.iloc[0] for t in TNAME]
    ax.bar(x + (k - 1.5) * w, v, w * 0.9, color=c, label=m)
ax.set_xticks(x, [TNAME[t] for t in TNAME])
ax.set_ylabel("LOO RMSE, decades of life (lower is better)")
ax.set_title("All four surrogates are within ±0.15 decades; the Gaussian process is tightest", loc="left", color=INK)
ax.legend(ncol=4, loc="upper left", fontsize=9)
ax.grid(axis="x", visible=False)
fig.tight_layout(); fig.savefig(OUT / "fig_model_comparison.png"); plt.close(fig)

# ---------------------------------------------------------------- 3. Sobol total indices (GP on min life and cross 4)
def sobol_total(model, n=4096, seed=1):
    rng = np.random.default_rng(seed)
    A, B = rng.random((n, 7)), rng.random((n, 7))
    fA, fB = model.predict(A), model.predict(B)
    var = np.var(np.r_[fA, fB])
    ST, S1 = [], []
    for j in range(7):
        ABj = A.copy(); ABj[:, j] = B[:, j]
        fAB = model.predict(ABj)
        ST.append(0.5 * np.mean((fA - fAB) ** 2) / var)
        S1.append(np.mean(fB * (fAB - fA)) / var)
    return np.array(S1), np.array(ST)

gp = {t: S.GP().fit(U, Y[t]) for t in ("min_life", "cross_4")}
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
order = np.arange(7)[::-1]
for ax, t in zip(axs, ("min_life", "cross_4")):
    s1, st = sobol_total(gp[t])
    ax.barh(order, st, color=BLUE, height=0.6, label="Total effect")
    ax.barh(order, s1, color="#a8c9f2", height=0.6, label="First-order (alone)")
    for yy, v in zip(order, st):
        ax.text(v + 0.01, yy, f"{v:.2f}", va="center", fontsize=8.5, color=INK2)
    ax.set_yticks(order, [S.LABEL[v] for v in S.VARS])
    ax.set_xlim(0, 1.08)
    ax.set_title(f"log₁₀ life: {TNAME[t]}", loc="left", color=INK, fontsize=10.5)
    ax.set_xlabel("Sobol index (share of variance)")
    ax.grid(axis="y", visible=False)
axs[0].legend(loc="lower right", fontsize=8.5)
fig.suptitle("Which tube thickness drives fatigue life? (Sobol indices on the GP surrogate)", x=0.02, ha="left",
             color=INK, fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(OUT / "fig_sobol.png"); plt.close(fig)

# ---------------------------------------------------------------- 4. one-at-a-time effect from baseline (signed)
base = np.full(7, 2.0)
u0 = S.scale(base[None])
y0 = gp["min_life"].predict(u0)[0]
eff_thin, eff_thick = [], []
for j in range(7):
    for tv, store in ((1.2, eff_thin), (3.2, eff_thick)):
        t = base.copy(); t[j] = tv
        store.append(gp["min_life"].predict(S.scale(t[None]))[0] - y0)
fig, ax = plt.subplots(figsize=(8.5, 4))
yy = np.arange(7)[::-1]
ax.barh(yy + 0.18, eff_thick, 0.34, color=BLUE, label="Tube thickened to 3.2 mm")
ax.barh(yy - 0.18, eff_thin, 0.34, color=ORANGE, label="Tube thinned to 1.2 mm")
ax.axvline(0, color=INK2, lw=1)
ax.set_yticks(yy, [S.LABEL[v] for v in S.VARS])
ax.set_xlabel("Change in log₁₀ minimum life vs. baseline (all tubes 2.0 mm)")
ax.set_title("Only the cradle tubes buy life; thickening the support or end cross shortens it", loc="left", color=INK)
ax.legend(loc="lower right", fontsize=9)
ax.grid(axis="y", visible=False)
fig.tight_layout(); fig.savefig(OUT / "fig_oat_effects.png"); plt.close(fig)

# ---------------------------------------------------------------- 5. mass share at baseline
a = np.array([sum(S.AREA[p] for p in S.VAR_PIDS[v]) for v in S.VARS]) * 2.0 * S.RHO
o = np.argsort(a)
fig, ax = plt.subplots(figsize=(7.5, 3.6))
ax.barh(np.arange(7), a[o], color=BLUE, height=0.6)
for i, v in enumerate(a[o]):
    ax.text(v + 0.05, i, f"{v:.2f} kg  ({100 * v / a.sum():.0f} %)", va="center", fontsize=8.5, color=INK2)
ax.set_yticks(np.arange(7), [S.LABEL[S.VARS[k]] for k in o])
ax.set_xlim(0, a.max() * 1.35)
ax.set_xlabel("Mass at baseline (2.0 mm), kg")
ax.set_title(f"Cradle tubes are {100 * a[0] / a.sum():.0f} % of the {a.sum():.2f} kg design-tube mass", loc="left",
             color=INK)
ax.grid(axis="y", visible=False)
fig.tight_layout(); fig.savefig(OUT / "fig_mass_share.png"); plt.close(fig)
print("figures written")
