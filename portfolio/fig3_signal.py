"""Figure 3: raw axle acceleration (4 laps) and its PSD with the dominant peaks identified."""
import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as sps
import figlib as F

x = np.loadtxt(F.U / "signals/out/pave_4laps_4ch.csv", delimiter=",", skiprows=1)
t, ch = x[:, 0], x[:, 1:]
FS = 512.0
NAMES = ["front vertical", "front fore-aft", "rear vertical", "rear fore-aft"]
COL = [F.CAT[0], F.CAT[2], F.CAT[1], F.CAT[3]]
env = np.convolve(ch[:, 0] ** 2, np.ones(256) / 256, "same") ** 0.5
rough = env > 1.0

fig = plt.figure(figsize=(16, 8.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], width_ratios=[2.2, 1], hspace=0.42, wspace=0.16)

# ---- (a) time history, front vertical
ax = fig.add_subplot(gs[0, 0])
ax.plot(t, ch[:, 0], color=COL[0], lw=0.35)
edges = np.flatnonzero(np.diff(np.r_[0, (~rough).astype(int), 0]))
for k0, k1 in zip(edges[::2], edges[1::2]):
    ax.axvspan(t[k0], t[min(k1, len(t) - 1)], color="#eceff2", zorder=0)
    ax.text(0.5 * (t[k0] + t[min(k1, len(t) - 1)]), 12.5, "turn", ha="center", fontsize=9, color=F.INK2)
for k in range(4):
    ax.text(k * 22.5 + 10, -14.5, f"lap {k + 1}: rough pave", ha="center", fontsize=9.5, color=F.INK2)
ax.set_xlim(0, 90); ax.set_ylim(-16, 15)
ax.set_xlabel("Time, s"); ax.set_ylabel("Acceleration, g")
rms = ch[:, 0].std(); rr = ch[rough, 0].std()
ax.set_title(f"a  Front axle vertical acceleration, 4 laps (RMS {rms:.2f} g; {rr:.2f} g on rough pave)", fontsize=13)
ins = fig.add_subplot(gs[0, 1])
k = (t >= 30) & (t <= 31)
ins.plot(t[k], ch[k, 0], color=COL[0], lw=1.0, label="front vertical")
ins.plot(t[k], ch[k, 2], color=COL[2], lw=0.9, alpha=0.9, label="rear vertical")
ins.set_xlim(30, 31); ins.set_ylim(-16, 15); ins.set_xlabel("Time, s")
ins.legend(fontsize=9.5, loc="lower right", ncol=2)
ins.set_title("1 s of rough pave: rear lags front by 0.168 s", fontsize=13)

# ---- (b) PSD of all four channels on the rough sections, peaks marked
ax = fig.add_subplot(gs[1, 0])
segs = np.split(np.arange(len(t)), np.where(np.diff(rough.astype(int)) != 0)[0] + 1)
blocks = [s for s in segs if rough[s[0]]]
P = []
for c in range(4):
    acc, n = 0, 0
    for s in blocks:
        f, p = sps.welch(ch[s, c], fs=FS, nperseg=2048, noverlap=1536)
        acc = acc + p * len(s); n += len(s)
    P.append(acc / n)
P = np.array(P)
band = (f >= 0.5) & (f <= 100)
for c in range(4):
    ax.loglog(f[band], P[c, band], color=COL[c], lw=1.6 if c in (0, 2) else 1.1, label=NAMES[c])
# dominant peaks of the front vertical spectrum
pk, _ = sps.find_peaks(np.log10(P[0, band]), prominence=0.25)
fb, Pb = f[band], P[0, band]
top = pk[np.argsort(Pb[pk])[::-1]][:3]
REF = [(2.0, "body bounce on the suspension"), (15.5, "wheel hop (unsprung mass on the tyre)"),
       (55.6, "cobble joints: 30 km/h over 0.15 m blocks")]
peaks = []
for i in top:
    name = min(REF, key=lambda r: abs(np.log(r[0] / fb[i])))[1]
    peaks.append((fb[i], Pb[i], name))
for (fp, pp, name), dy in zip(sorted(peaks), (2.8, 3.2, 3.0)):
    ax.scatter(fp, pp, s=90, facecolor="none", edgecolor=F.INK, lw=1.6, zorder=5)
    ax.annotate(f"{fp:.1f} Hz", (fp, pp), (fp, pp * dy), ha="center", fontsize=10.5, fontweight="bold", color=F.INK,
                arrowprops=dict(arrowstyle="-", color=F.INK, lw=0.9))
ax.set_xlim(0.5, 100); ax.set_ylim(1e-4, 3)
ax.set_xlabel("Frequency, Hz"); ax.set_ylabel("Acceleration PSD, g²/Hz")
ax.set_title("b  Power spectral density of the four axle channels (rough sections)", fontsize=13)
ax.legend(loc="upper left", fontsize=10, ncol=2)

# ---- (c) peak table and what the PSD feeds
ax = fig.add_subplot(gs[1, 1]); ax.axis("off")
ax.set_title("c  Dominant peaks (front vertical)", fontsize=13)
y = 0.9
for fp, pp, name in sorted(peaks):
    share = P[0, band][(fb > fp * 0.8) & (fb < fp * 1.25)].sum() / P[0, band].sum()
    ax.text(0, y, f"{fp:.1f} Hz", fontsize=15, fontweight="bold", color=F.DATA, transform=ax.transAxes, va="top")
    ax.text(0.30, y, f"{name}\n{100 * share:.0f} % of the signal variance within ±25 %", fontsize=10.5,
            color=F.INK, transform=ax.transAxes, va="top", linespacing=1.35)
    y -= 0.2
ax.text(0, 0.24, "The 4 × 4 PSD matrix (auto- and cross-spectra, with the\n0.168 s front-to-rear delay at 30 km/h) "
        "is the input to the\nspectral fatigue analysis: one matrix stands in for 80 s\nof rough pave, independent of "
        "the signal length.", fontsize=10.5, color=F.INK2, transform=ax.transAxes, va="top", linespacing=1.4)
fig.savefig(F.OUT / "fig3_signal_psd.png")
print([(round(a, 2), b) for a, _, b in sorted(peaks)])
