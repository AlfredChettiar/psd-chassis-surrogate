"""Time domain vs frequency domain: table and figures (run after td_fesafe.py).

Time domain = OptiStruct modal transient with the PSD deck's own damping (GE 0.2 / 0.04 via PARAM,W4) and the raw
4-channel signal, then fe-safe rainflow on the critical plane. Frequency domain = the DOE's PSD runs (untouched).
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "figures"; OUT.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "figure.dpi": 150})
FS = 512.0


def rd(p):
    return {r.get("case") or r["run"]: r for r in csv.DictReader(open(p))}


doe, ver = rd(ROOT / "doe" / "doe_results.csv"), rd(ROOT / "doe" / "verify_results.csv")
fine, td = rd(HERE / "frf_fine" / "frf_fine_results.csv"), rd(HERE / "td_fesafe" / "td_results.csv")
L = lambda r: 4 * float(r["min_life_repeats"])
keys = ["Frequency domain: PSD + Dirlik (DOE runs)", "Frequency domain, 0.02 Hz FRF steps",
        "Time domain: transient + rainflow, S-N", "Time domain: transient + rainflow, strain-life"]
table = []
for name, coarse, run in (("baseline", doe["0"], "0"), ("optimum", ver["201"], "201")):
    table.append({"design": name, keys[0]: L(coarse), keys[1]: L(fine[run]),
                  keys[2]: L(td[f"{name}_mtranGE_SN"]), keys[3]: L(td[f"{name}_mtranGE_EN"])})
with open(OUT / "td_vs_psd_lives.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["design"] + [k + " [laps]" for k in keys])
    for r in table: w.writerow([r["design"]] + [round(r[k]) for k in keys])
for r in table:
    print(r["design"], {k: round(r[k]) for k in keys})

fig, ax = plt.subplots(figsize=(9, 4.6))
cols = [INK2, "#aaaaaa", BLUE, AQUA]
x = np.arange(2); w = 0.19
for k, (key, c) in enumerate(zip(keys, cols)):
    v = [r[key] for r in table]
    ax.bar(x + (k - 1.5) * w, v, w * 0.9, color=c, label=key)
    for xi, vi in zip(x, v):
        ax.text(xi + (k - 1.5) * w, vi * 1.12, f"{vi:,.0f}", ha="center", fontsize=8, color=INK2)
ax.axhline(100, color=INK, lw=0.9, ls="--"); ax.text(1.62, 108, "target 100 laps", fontsize=8.5, color=INK2, ha="right")
ax.set_yscale("log"); ax.set_ylim(10, 1e5)
ax.set_xticks(x, ["Baseline (all tubes 2.0 mm)", "Optimum (cradle 1.6, others 1.2 mm)"])
ax.set_ylabel("Minimum fatigue life, laps (log scale)")
ax.set_title("Same model, boundary conditions and damping: PSD is about 2x conservative", loc="left", color=INK)
ax.legend(fontsize=8.5, ncol=2, loc="upper left"); ax.grid(axis="x", visible=False)
fig.tight_layout(); fig.savefig(OUT / "fig_td_vs_psd_lives.png"); plt.close(fig)

# ---------------------------------------------------------------- hot-spot stress, element 16145 top fibre, 90 deg plane
def read_frf(p):
    lines = Path(p).read_text().splitlines(); data, f, i = {}, None, 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("$FREQUENCY"): f = float(ln.split("=")[1]); data[f] = {}; i += 1; continue
        if ln.startswith("$") or ln.startswith("-CONT-"): i += 1; continue
        p_ = ln.split(); data[f][int(p_[0])] = float(p_[2]) + 1j * float(lines[i + 2].split()[1]); i += 4
    fr = np.array(sorted(data)); return fr, np.array([[data[x][m] for m in range(1, 14)] for x in fr])

Qraw = np.loadtxt(HERE / "baseline_fesafe" / "modal_coordinates_raw.csv", delimiter=",", skiprows=1)[:, 1:]
St = np.loadtxt(HERE / "baseline_fesafe" / "check_element_16145.csv", delimiter=",", skiprows=1)
sig = np.linalg.lstsq(Qraw, St[:, 11], rcond=None)[0]            # modal stress of each mode at the hot spot
q = np.loadtxt(HERE / "baseline_GE_fesafe" / "modal_coordinates.csv", delimiter=",", skiprows=1)[:, 1:]
y = q @ sig; y34 = q[:, 2:4] @ sig[2:4]; yel = q[:, 4:] @ sig[4:]
t = np.arange(len(y)) / FS
xin = np.loadtxt(ROOT.parent / "signals" / "out" / "pave_4laps_4ch.csv", delimiter=",", skiprows=1)[:, 1:]
env = np.convolve(xin[:, 0] ** 2, np.ones(256) / 256, "same") ** 0.5
rough = np.r_[env > 1.0, False][:len(y)]

fig, axs = plt.subplots(2, 1, figsize=(9.5, 5.6), gridspec_kw={"height_ratios": [1.2, 1]})
ax = axs[0]; ax.plot(t, y, color=BLUE, lw=0.4)
edges = np.flatnonzero(np.diff(np.r_[0, (~rough).astype(int), 0]))
for k0, k1 in zip(edges[::2], edges[1::2]):
    ax.axvspan(t[k0], t[min(k1, len(t) - 1)], color="#ececec", zorder=0)
ax.set_xlim(0, 90); ax.set_ylabel("Normal stress, MPa"); ax.set_xlabel("Time, s (grey = smooth corner sections)")
ax.set_title("Hot spot (RH cradle at the support-stay joint), OptiStruct transient, 1 repeat = 4 laps", loc="left", color=INK)
ax = axs[1]; k = (t >= 40) & (t <= 44)
ax.plot(t[k], y[k], color=BLUE, lw=1.2, label="total")
ax.plot(t[k], y34[k], color=ORANGE, lw=1.0, label="modes 3-4 (wheel masses on the suspension)")
ax.plot(t[k], yel[k], color=AQUA, lw=1.0, label="elastic frame modes, 24-174 Hz")
ax.set_xlabel("Time, s"); ax.set_ylabel("MPa"); ax.legend(fontsize=8, loc="lower left", ncol=3)
fig.tight_layout(); fig.savefig(OUT / "fig_hotspot_stress.png"); plt.close(fig)

# ---------------------------------------------------------------- stress spectrum: frequency domain vs time domain
txt = (ROOT / "1" / "psd_inputs5" / "rough_pave_4ch.psd").read_text().splitlines(); B, cur = {}, None
for l in txt:
    if l.startswith("#PSD_") or l.startswith("#CPSD_"): cur = l[1:].split()[0]; B[cur] = []; continue
    if cur and l.strip() and not l.startswith("#"): B[cur].append([float(v) for v in l.split()])
B = {kk: np.array(v) for kk, v in B.items()}; f = B["PSD_0_0_frq"][:, 0]; df = f[1] - f[0]
G = np.zeros((len(f), 4, 4), complex)
for i in range(4): G[:, i, i] = B[f"PSD_{i}_{i}_frq"][:, 1]
for i in range(4):
    for j in range(i + 1, 4):
        c = B[f"CPSD_{i}_{j}_frq"]; G[:, i, j] = c[:, 1] - 1j * c[:, 2]; G[:, j, i] = np.conj(G[:, i, j])
H = np.stack([read_frf(ROOT / "1" / "psd_inputs5" / f"frame_all_11_psd5_{c}.pch")[1] for c in (1, 2, 3, 4)])
fr = read_frf(ROOT / "1" / "psd_inputs5" / "frame_all_11_psd5_1.pch")[0]
# evaluate on the FRF's own frequencies (as fe-safe does) and interpolate the smooth input PSD matrix onto them
Gi = np.array([[np.interp(fr, f, G[:, i, j].real) + 1j * np.interp(fr, f, G[:, i, j].imag) for j in range(4)]
               for i in range(4)]).transpose(2, 0, 1)
s = H @ sig
Gfd = np.real(np.einsum("cf,fcd,df->f", s, Gi, s.conj()))
def welch(xx, nfft=2048):
    wn = np.hanning(nfft); acc = 0; n = 0
    for k0 in range(0, len(xx) - nfft + 1, nfft // 2):
        X = np.fft.rfft((xx[k0:k0 + nfft] - xx[k0:k0 + nfft].mean()) * wn); acc = acc + np.abs(X) ** 2; n += 1
    return np.fft.rfftfreq(nfft, 1 / FS), 2 * acc / (n * FS * (wn ** 2).sum())
segs = np.split(np.arange(len(y)), np.where(np.diff(rough.astype(int)) != 0)[0] + 1)
yr = np.concatenate([y[s_] for s_ in segs if rough[s_[0]]])
ft, Gtd = welch(yr)
rms_fd, rms_td = np.sqrt(np.trapz(Gfd, fr)), yr.std()
fig, ax = plt.subplots(figsize=(8.5, 4))
ax.loglog(fr, Gfd, color=INK2, lw=1.6, label=f"frequency domain (FRF x input PSD), RMS {rms_fd:.0f} MPa")
ax.loglog(ft[1:], Gtd[1:], color=BLUE, lw=1.1, label=f"time domain (transient), rough sections, RMS {rms_td:.0f} MPa")
ax.set_xlim(0.5, 100); ax.set_xlabel("Frequency, Hz"); ax.set_ylabel("Stress PSD, MPa²/Hz")
ax.set_title("Hot-spot stress spectrum, baseline: same shape, frequency domain 6 % higher", loc="left", color=INK)
ax.legend(fontsize=8.5, loc="lower left")
fig.tight_layout(); fig.savefig(OUT / "fig_hotspot_spectrum.png"); plt.close(fig)
print(f"hot-spot stress RMS: frequency domain {rms_fd:.1f} MPa, time domain {rms_td:.1f} MPa")
