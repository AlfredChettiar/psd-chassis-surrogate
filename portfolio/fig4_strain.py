"""Figure 4: time-domain durability of the hot-spot strain history (virtual strain gauge, optimised frame)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import figlib as F
import strainlife as S

d = np.loadtxt(F.U / "portfolio_data/gauge_optimum_e16145.csv", delimiter=",", skiprows=1)
t, eps = d[:, 0], d[:, 4]
ue = 1e6 * eps
r = S.analyse(eps)
D = r["damage"].sum()
life_rep = 1 / D
LAPS = 4

fig = plt.figure(figsize=(16, 9.2))
gs = fig.add_gridspec(2, 3, height_ratios=[0.9, 1.15], hspace=0.42, wspace=0.3)

# ---- (a) strain history
ax = fig.add_subplot(gs[0, :])
ax.plot(t, ue, color=F.DATA, lw=0.35)
big = np.argsort(r["damage"])[::-1][:10]
ax.scatter(t[r["idx"][big]], ue[r["idx"][big]], s=40, facecolor="none", edgecolor="#c2410c", lw=1.4, zorder=4,
           label="closing points of the 10 most damaging cycles")
ax.set_xlim(0, 90); ax.set_xlabel("Time, s"); ax.set_ylabel("Strain, µε")
ax.set_title(f"a  Strain at the hot spot (RH cradle, support-stay joint), 4 laps: "
             f"RMS {ue.std():.0f} µε, peaks {ue.max():+.0f} / {ue.min():+.0f} µε", fontsize=13)
ax.legend(loc="lower right", fontsize=10)

# ---- (b) rainflow matrix (range x mean)
ax = fig.add_subplot(gs[1, 0])
rb = np.linspace(0, 1e6 * r["range"].max() * 1.02, 26); mb = np.linspace(-1600, 1600, 25)
H, _, _ = np.histogram2d(1e6 * r["mean"], 1e6 * r["range"], bins=[mb, rb], weights=r["count"])
Hm = np.ma.masked_where(H <= 0, H)
pc = ax.pcolormesh(rb, mb, Hm, cmap=plt.cm.Blues, norm=LogNorm(vmin=0.5, vmax=H.max()), shading="flat")
cb = fig.colorbar(pc, ax=ax, pad=0.02); cb.set_label("Cycles per bin, 1 repeat", fontsize=10)
ax.set_xlabel("Strain range, µε"); ax.set_ylabel("Mean strain, µε")
ax.set_title(f"b  Rainflow matrix: {r['count'].sum():,.0f} cycles per repeat", fontsize=13)
ax.grid(False)

# ---- (c) damage by strain range
ax = fig.add_subplot(gs[1, 1])
db = np.linspace(0, 1e6 * r["range"].max() * 1.02, 30)
cnt, _ = np.histogram(1e6 * r["range"], db, weights=r["count"])
dmg, _ = np.histogram(1e6 * r["range"], db, weights=r["damage"])
bc = 0.5 * (db[1:] + db[:-1]); w = db[1] - db[0]
ax.bar(bc, 100 * dmg / D, width=w * 0.92, color=F.DATA, label="share of damage")
ax2 = ax.twinx()
ax2.step(db[:-1], np.cumsum(cnt[::-1])[::-1], where="post", color=F.INK2, lw=1.2)
ax2.set_yscale("log"); ax2.set_ylabel("Cycles with at least this range", color=F.INK2, fontsize=10)
ax2.tick_params(axis="y", colors=F.INK2, labelsize=9); ax2.grid(False); ax2.spines["right"].set_visible(True)
endurance = 2 * S.SF / S.E * S.CAEL ** S.B * 1e6 + 2 * S.EF * S.CAEL ** S.C * 1e6
ax.axvline(endurance, color=F.INK, lw=0.9, ls="--")
ax.text(endurance * 1.02, ax.get_ylim()[1] * 0.92, "endurance\nrange", fontsize=9.5, color=F.INK, va="top")
ax.set_xlabel("Strain range, µε"); ax.set_ylabel("Share of damage, %")
nd = (r["damage"] > 0).sum()
ax.set_title(f"c  Damage: {nd} of {r['count'].sum():,.0f} cycles do all of it", fontsize=13)

# ---- (d) cumulative damage over the repeat and the life
ax = fig.add_subplot(gs[1, 2])
order = np.argsort(r["idx"])
cum = np.cumsum(r["damage"][order]) / D
ax.plot(t[r["idx"][order]], 100 * cum, color=F.DATA, lw=1.8)
ax.set_xlim(0, 90); ax.set_ylim(0, 102)
ax.set_xlabel("Time, s"); ax.set_ylabel("Cumulative damage, % of one repeat")
for k in range(1, 4):
    ax.axvline(22.5 * k, color=F.RULE, lw=1)
ax.set_title("d  Damage accumulation and life", fontsize=13)
ax.text(0.04, 0.95, f"Damage per repeat (4 laps): {D:.2e}\nLife = 1 / damage = {life_rep:,.0f} repeats\n"
        f"         = {LAPS * life_rep:,.0f} laps", transform=ax.transAxes, va="top", fontsize=11.5, color=F.INK,
        bbox=dict(boxstyle="square,pad=0.45", fc="#e4f1f4", ec="none"), linespacing=1.5)
fig.savefig(F.OUT / "fig4_strain_rainflow.png")
print(f"life {LAPS * life_rep:.0f} laps, damage {D:.3e}, damaging cycles {nd}")
