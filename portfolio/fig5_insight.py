"""Figure 5: what drives fatigue life (Sobol, one-at-a-time effects) and the mass-life trade-off."""
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import figlib as F
sys.path.insert(0, "/home/claude/psd/surrogate")
import surrogate as S          # GP surrogate (same settings as the optimisation)

d, X, Y = S.load()
U = S.scale(X)
gp = S.GP().fit(U, Y["min_life"])
LAB = [f"{v}  {n}" for v, n, _ in F.VARS]


def sobol(model, n=4096, seed=1):
    rng = np.random.default_rng(seed)
    A, B = rng.random((n, 7)), rng.random((n, 7))
    fA, fB = model.predict(A), model.predict(B)
    var = np.var(np.r_[fA, fB]); ST, S1 = [], []
    for j in range(7):
        ABj = A.copy(); ABj[:, j] = B[:, j]; fAB = model.predict(ABj)
        ST.append(0.5 * np.mean((fA - fAB) ** 2) / var); S1.append(np.mean(fB * (fAB - fA)) / var)
    return np.array(S1), np.array(ST)


fig = plt.figure(figsize=(16, 6.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25], wspace=0.55)
yy = np.arange(7)[::-1]

ax = fig.add_subplot(gs[0])
s1, st = sobol(gp)
ax.barh(yy, st, color="#9fd0db", height=0.62, label="total effect (incl. interactions)")
ax.barh(yy, s1, color=F.DATA, height=0.62, label="alone (first order)")
for y_, v in zip(yy, st):
    ax.text(v + 0.015, y_, f"{100 * v:.0f} %", va="center", fontsize=10, color=F.INK2)
ax.set_yticks(yy, LAB); ax.set_xlim(0, 1.12); ax.grid(axis="y", visible=False)
ax.set_xlabel("Share of the variance of log fatigue life")
ax.set_title("a  What drives frame life (Sobol indices)", fontsize=13)
ax.legend(loc="lower right", fontsize=10)

ax = fig.add_subplot(gs[1])
base = np.full(7, 2.0); y0 = gp.predict(S.scale(base[None]))[0]
th, tn = [], []
for j in range(7):
    for tv, store in ((3.2, th), (1.2, tn)):
        t = base.copy(); t[j] = tv; store.append(10 ** (gp.predict(S.scale(t[None]))[0] - y0))
th, tn = np.array(th), np.array(tn)
ax.barh(yy + 0.18, th - 1, 0.34, left=1, color=F.DATA, label="tube thickened to 3.2 mm")
ax.barh(yy - 0.18, tn - 1, 0.34, left=1, color=F.CAT[1], label="tube thinned to 1.2 mm")
for y_, a, b in zip(yy, th, tn):
    for v, dy in ((a, 0.18), (b, -0.18)):
        if abs(np.log10(v)) > 0.05:
            ax.text(v * (1.15 if v > 1 else 0.87), y_ + dy, (f"\u00d7{v:,.0f}" if v >= 10 else f"\u00d7{v:.2g}"), va="center",
                    ha="left" if v > 1 else "right", fontsize=9, color=F.INK2)
ax.set_xscale("log"); ax.axvline(1, color=F.INK, lw=1); ax.set_xlim(2e-3, 3e3)
ax.set_yticks(yy, [v for v, _, _ in F.VARS]); ax.grid(axis="y", visible=False)
ax.set_xlabel("Life relative to the baseline (one tube changed, others 2.0 mm)")
ax.set_title("b  One tube at a time", fontsize=13)
ax.legend(loc="lower right", fontsize=9.5)
ax.text(0.52, 0.62, "Thicker supports (P2) pull load\ninto the cradle and shorten its life;\nP3\u2013P7 barely matter",
        transform=ax.transAxes, fontsize=9.5, color=F.INK2, va="top")

ax = fig.add_subplot(gs[2])
doe = pd.read_csv("/home/claude/psd/surrogate/doe_results.csv")
par = pd.read_csv("/home/claude/psd/surrogate/out/pareto.csv")
ver = pd.read_csv("/home/claude/psd/surrogate/out/verification_table.csv")
ok = doe.min_life_laps >= 100
ax.scatter(doe.mass_design_tubes_kg[~ok], doe.min_life_laps[~ok], s=24, facecolor="white", edgecolor=F.REF,
           label="DOE design below 100 laps")
ax.scatter(doe.mass_design_tubes_kg[ok], doe.min_life_laps[ok], s=24, color="#9fd0db", edgecolor="white", lw=0.6,
           label="DOE design meeting 100 laps")
ax.plot(par.mass_kg, par.pred_min_life_laps, color=F.DATA, lw=2, drawstyle="steps-post", label="surrogate optimum front")
ax.scatter(ver.mass_kg, ver.fe_life_laps, s=70, marker="D", color=F.DATA, edgecolor="white", lw=1.2, zorder=5,
           label="optimised designs, FE re-analysed")
b0 = doe[doe.run == 0].iloc[0]
ax.scatter([b0.mass_design_tubes_kg], [b0.min_life_laps], s=90, marker="s", color=F.INK, zorder=6, label="baseline")
ax.axhline(100, color=F.INK2, lw=0.9, ls="--"); ax.text(10.3, 112, "target", fontsize=9.5, color=F.INK2, ha="right")
o = ver.sort_values("mass_kg").iloc[0]
ax.annotate(f"optimum {o.mass_kg:.2f} kg, {o.fe_life_laps:.0f} laps\n−27 % tube mass", (o.mass_kg, o.fe_life_laps),
            (8.0, 18), fontsize=10, arrowprops=dict(arrowstyle="-", color=F.INK2, lw=0.8))
ax.set_yscale("log"); ax.set_xlabel("Design-tube mass, kg"); ax.set_ylabel("Minimum fatigue life, laps")
ax.set_title("c  Mass vs life: 101 FE designs and the optimum front", fontsize=13)
ax.legend(loc="upper left", fontsize=9)
fig.savefig(F.OUT / "fig5_insight.png")
print("ok", np.round(st, 3))
