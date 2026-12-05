"""
Synthetic 4-lap Belgian-pave-style spindle acceleration signal (4 channels).

Physics, kept deliberately simple and reproducible (seeded):
  road profile   ISO 8608 displacement PSD  Gd(n) = Gd(n0) (n/n0)^-2,  n0 = 0.1 cyc/m
                 rough  = ISO class E (pave),  smooth (turns) = ISO class A
                 + a narrow-band cobble-joint component (block pitch ~0.15 m)
                 + tyre contact-patch envelopment filter
  wheel input    rear road = front road delayed by wheelbase / speed
  spindle accel  2-DOF quarter car per axle (sprung + unsprung mass, suspension, tyre)
  longitudinal   partially coherent with vertical (coherence ~ RHO^2), shaped by the same
                 quarter-car dynamics; an approximation, stated as such
  scaling        overall RMS of each vertical channel = 3.0 g; longitudinal = 1.5 g

Lap structure: [rough ROUGH_S s] -> [smooth TURN_S s] repeated 4 times, cosine-tapered.
Channel order matches the OptiStruct subcases:
  1 front_vertical (node 62872 DOF3)   2 front_horizontal (62872 DOF1)
  3 rear_vertical  (node 62873 DOF3)   4 rear_horizontal  (62873 DOF1)
All channels in g, sample rate FS.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import signal as sps
from scipy import stats

OUT = Path(__file__).resolve().parent / "out"
SEED = 20261128

# ---------------- user requirements ----------------
TARGET_RMS_VERT_G = 3.0
TARGET_RMS_HORZ_G = 1.5          # assumption: longitudinal = 50 % of vertical
N_LAPS = 4
ROUGH_S = 20.0                   # rough pave section per lap
TURN_S = 2.5                     # smooth turn per lap = 12.5 % of rough (spec: <= 10-15 %)
TAPER_S = 0.25                   # cosine blend at each rough/smooth change

# ---------------- signal / vehicle ----------------
FS = 512                         # Hz
F_LO, F_HI = 0.5, 100.0          # band of interest (Hz)
WHEELBASE = 1.4                  # m (same as the CAD)
DELAY_SAMPLES = 86               # -> delay 0.168 s, speed 30.0 km/h
SPEED = WHEELBASE / (DELAY_SAMPLES / FS)
G = 9.80665

ISO_E = 4096e-6                  # Gd(n0) m^3, class E geometric mean (rough pave)
ISO_A = 16e-6                    # class A (smooth asphalt)
N0 = 0.1
COBBLE_PITCH = 0.15              # m
COBBLE_RMS = 0.002               # m, height scatter of block joints
COBBLE_BW = 0.25                 # relative bandwidth of the joint component
PATCH_L = 0.08                   # m, tyre contact length (envelopment filter)
RHO = 0.6                        # vertical-longitudinal correlation

AXLE = {   # quarter-car parameters per axle (wheel rates, generic loaded roadster)
    "front": dict(ms=120.0, mu=18.0, ks=20e3, cs=1200.0, kt=150e3, ct=100.0),
    "rear":  dict(ms=190.0, mu=22.0, ks=30e3, cs=1800.0, kt=180e3, ct=120.0),
}


def road_psd_time(f, gd0, rng_extra=False):
    """Temporal road displacement PSD (m^2/Hz) at the vehicle speed."""
    n = np.maximum(f / SPEED, 1e-6)
    g = gd0 * (n / N0) ** -2 / SPEED
    return g


def synth(psd_one_sided, n, rng):
    """Gaussian random process with the given one-sided PSD (random-phase FFT synthesis)."""
    f = np.fft.rfftfreq(n, 1 / FS)
    df = f[1]
    amp = np.sqrt(psd_one_sided * df / 2) * n
    amp[0] = 0.0
    phase = rng.uniform(0, 2 * np.pi, len(f))
    X = amp * np.exp(1j * phase)
    return np.fft.irfft(X, n)


def make_road(n, gd0, rng):
    f = np.fft.rfftfreq(n, 1 / FS)
    psd = road_psd_time(f, gd0)
    band = (f >= F_LO * 0.5) & (f <= F_HI * 1.2)
    x = synth(np.where(band, psd, 0.0), n, rng)
    if gd0 == ISO_E:  # cobble joints: narrow band around v / pitch
        fc = SPEED / COBBLE_PITCH
        bw = COBBLE_BW * fc
        shape = np.exp(-0.5 * ((f - fc) / (bw / 2.355)) ** 2)
        shape /= np.trapezoid(shape, f)
        x = x + synth(COBBLE_RMS ** 2 * shape, n, rng)
    return x


def envelopment(x):
    """Tyre contact-patch moving-average filter (sinc in spatial frequency)."""
    n = len(x)
    f = np.fft.rfftfreq(n, 1 / FS)
    H = np.sinc(f / SPEED * PATCH_L)
    return np.fft.irfft(np.fft.rfft(x) * H, n)


def quarter_car_accel(zr, p):
    """Unsprung (spindle) acceleration in m/s^2 for road input zr (m)."""
    n = len(zr)
    w = 2 * np.pi * np.fft.rfftfreq(n, 1 / FS)
    Zr = np.fft.rfft(zr)
    ms, mu, ks, cs, kt, ct = (p[k] for k in ("ms", "mu", "ks", "cs", "kt", "ct"))
    a11 = -w**2 * ms + 1j * w * cs + ks
    a12 = -(1j * w * cs + ks)
    a22 = -w**2 * mu + 1j * w * (cs + ct) + ks + kt
    rhs = (kt + 1j * w * ct) * Zr
    det = a11 * a22 - a12 * a12
    Zu = a11 * rhs / det
    Au = -(w**2) * Zu
    return np.fft.irfft(Au, n)


def band_limit(x):
    sos = sps.butter(4, [F_LO, F_HI], btype="bandpass", fs=FS, output="sos")
    return sps.sosfiltfilt(sos, x)


def envelope_weights(n_total):
    """w = 1 on rough pave, 0 on smooth turns, cosine tapers between."""
    t = np.arange(n_total) / FS
    lap = ROUGH_S + TURN_S
    w = np.zeros(n_total)
    for k in range(N_LAPS):
        t0 = k * lap
        a, b = t0, t0 + ROUGH_S
        w += np.clip((t - a) / TAPER_S + 0.5, 0, 1) * np.clip((b - t) / TAPER_S + 0.5, 0, 1)
    w = np.clip(w, 0, 1)
    return 0.5 - 0.5 * np.cos(np.pi * w)   # smooth the ramps


def section_masks(n):
    t = np.arange(n) / FS
    lap = ROUGH_S + TURN_S
    rough = np.zeros(n, bool)
    smooth = np.zeros(n, bool)
    for k in range(N_LAPS):
        t0 = k * lap
        rough |= (t >= t0 + TAPER_S) & (t < t0 + ROUGH_S - TAPER_S)
        smooth |= (t >= t0 + ROUGH_S + TAPER_S) & (t < t0 + lap - TAPER_S)
    return rough, smooth


def psd_matrix(X, segments=None, nperseg=2048):
    """Welch auto/cross PSD matrix (Hann, 50 % overlap). X: (4, n). Averages over segments."""
    chans = X.shape[0]
    acc, count, f = None, 0, None
    segs = segments or [(0, X.shape[1])]
    for a, b in segs:
        S = np.empty((chans, chans, nperseg // 2 + 1), complex)
        for i in range(chans):
            for j in range(chans):
                f, Pij = sps.csd(X[i, a:b], X[j, a:b], fs=FS, window="hann",
                                 nperseg=nperseg, noverlap=nperseg // 2, scaling="density")
                S[i, j] = Pij
        w = b - a
        acc = S * w if acc is None else acc + S * w
        count += w
    return f, acc / count


def write_psd_csv(path, f, S, names):
    keep = (f >= F_LO) & (f <= F_HI)
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        head = ["freq_Hz"]
        for i in range(4):
            for j in range(i, 4):
                if i == j:
                    head.append(f"PSD_{names[i]}_g2/Hz")
                else:
                    head += [f"CSD_{names[i]}_{names[j]}_re", f"CSD_{names[i]}_{names[j]}_im"]
        wr.writerow(head)
        for k in np.where(keep)[0]:
            row = [f"{f[k]:.4f}"]
            for i in range(4):
                for j in range(i, 4):
                    if i == j:
                        row.append(f"{S[i, i, k].real:.6e}")
                    else:
                        row += [f"{S[i, j, k].real:.6e}", f"{S[i, j, k].imag:.6e}"]
            wr.writerow(row)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    n = int(round(N_LAPS * (ROUGH_S + TURN_S) * FS))
    pad = 4 * FS                     # settle filters, plus room for the rear delay
    N = n + 2 * pad + DELAY_SAMPLES

    w_env = np.concatenate([np.zeros(pad + DELAY_SAMPLES), envelope_weights(n), np.zeros(pad)])

    def road_pair():
        rough = make_road(N, ISO_E, rng)
        smooth = make_road(N, ISO_A, rng)
        return envelopment(w_env * rough + (1 - w_env) * smooth)

    road_v = road_pair()             # vertical road profile along the track
    road_x = road_pair()             # independent profile for the longitudinal part

    # front wheel sees the road at sample i, rear wheel sees it DELAY_SAMPLES later
    def front(x):
        return x[DELAY_SAMPLES:]

    def rear(x):
        return x[:-DELAY_SAMPLES]

    ch = {}
    for axle, sel in (("front", front), ("rear", rear)):
        p = AXLE[axle]
        av = band_limit(quarter_car_accel(sel(road_v), p))
        ax_ind = band_limit(quarter_car_accel(sel(road_x), p))
        av_s = av / av.std()
        ax_s = ax_ind / ax_ind.std()
        ah = RHO * av_s + math.sqrt(1 - RHO**2) * ax_s
        ch[f"{axle}_vertical"] = av
        ch[f"{axle}_horizontal"] = ah

    names = ["front_vertical", "front_horizontal", "rear_vertical", "rear_horizontal"]
    X = np.vstack([ch[k][pad:pad + n] for k in names])
    targets = [TARGET_RMS_VERT_G, TARGET_RMS_HORZ_G, TARGET_RMS_VERT_G, TARGET_RMS_HORZ_G]
    for i, tgt in enumerate(targets):
        X[i] -= X[i].mean()
        X[i] *= tgt / np.sqrt(np.mean(X[i] ** 2))       # now in g
    t = np.arange(n) / FS

    # ---------------- statistics ----------------
    rough, smooth = section_masks(n)
    st = {}
    for i, nm in enumerate(names):
        x = X[i]
        st[nm] = dict(
            rms_overall_g=float(np.sqrt(np.mean(x**2))),
            rms_rough_g=float(np.sqrt(np.mean(x[rough] ** 2))),
            rms_smooth_g=float(np.sqrt(np.mean(x[smooth] ** 2))),
            peak_g=float(np.abs(x).max()),
            crest_overall=float(np.abs(x).max() / np.sqrt(np.mean(x**2))),
            kurtosis_rough=float(stats.kurtosis(x[rough], fisher=False)),
            kurtosis_overall=float(stats.kurtosis(x, fisher=False)),
            skewness_rough=float(stats.skew(x[rough])),
        )
    lag = np.argmax(sps.correlate(X[2], X[0], mode="full")) - (n - 1)
    meta = dict(fs_Hz=FS, duration_s=n / FS, samples=n, laps=N_LAPS, rough_s_per_lap=ROUGH_S,
                smooth_s_per_lap=TURN_S, smooth_to_rough_ratio=TURN_S / ROUGH_S,
                speed_kmh=SPEED * 3.6, front_rear_delay_s=DELAY_SAMPLES / FS,
                recovered_delay_s=lag / FS, band_Hz=[F_LO, F_HI], units="g", seed=SEED,
                channels=names, stats=st)

    # ---------------- PSD matrices ----------------
    lap = ROUGH_S + TURN_S
    rough_segs = [(int((k * lap + TAPER_S) * FS), int((k * lap + ROUGH_S - TAPER_S) * FS)) for k in range(N_LAPS)]
    smooth_segs = [(int((k * lap + ROUGH_S + TAPER_S) * FS), int(((k + 1) * lap - TAPER_S) * FS)) for k in range(N_LAPS)]
    f, S_all = psd_matrix(X)
    _, S_rough = psd_matrix(X, rough_segs)
    _, S_smooth = psd_matrix(X, smooth_segs, nperseg=512)
    fs_, = [None]
    f_s = sps.csd(X[0, :1024], X[0, :1024], fs=FS, nperseg=512)[0]
    keep = (f >= F_LO) & (f <= F_HI)
    meta["parseval_check_g"] = {nm: float(np.sqrt(np.trapezoid(S_all[i, i].real, f))) for i, nm in enumerate(names)}
    write_psd_csv(OUT / "psdm_whole_4laps.csv", f, S_all, names)
    write_psd_csv(OUT / "psdm_rough_block.csv", f, S_rough, names)
    write_psd_csv(OUT / "psdm_smooth_block.csv", f_s, S_smooth, names)

    # ---------------- time history files ----------------
    with open(OUT / "pave_4laps_4ch.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["time_s"] + [f"{nm}_g" for nm in names])
        for k in range(n):
            wr.writerow([f"{t[k]:.6f}"] + [f"{X[i, k]:.6f}" for i in range(4)])
    for i, nm in enumerate(names):   # single-column files (one value per line, dt = 1/FS)
        np.savetxt(OUT / f"ch{i + 1}_{nm}.txt", X[i], fmt="%.6f",
                   header=f"{nm} spindle acceleration, g, sample rate {FS} Hz, dt {1 / FS:.9f} s, "
                          f"{n} samples", comments="# ")
    (OUT / "signal_summary.json").write_text(json.dumps(meta, indent=2))

    # ---------------- plots ----------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = ["#1f77b4", "#ff7f0e", "#d62728", "#9467bd"]
    fig, axs = plt.subplots(4, 1, figsize=(14, 10), sharex=True)
    for i, nm in enumerate(names):
        axs[i].plot(t, X[i], lw=0.3, color=cols[i])
        axs[i].set_ylabel("g")
        axs[i].set_title(f"{nm}: RMS {st[nm]['rms_overall_g']:.2f} g overall, "
                         f"{st[nm]['rms_rough_g']:.2f} g rough, {st[nm]['rms_smooth_g']:.2f} g smooth",
                         fontsize=10, loc="left")
        for k in range(N_LAPS):
            axs[i].axvspan(k * lap + ROUGH_S, (k + 1) * lap, color="0.85", lw=0)
    axs[-1].set_xlabel("time (s)   grey = smooth turn sections")
    fig.suptitle(f"Synthetic pave spindle accelerations: {N_LAPS} laps, {n / FS:.0f} s, {FS} Hz", fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT / "time_history.png", dpi=120)

    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    for i, nm in enumerate(names):
        axs[0].semilogy(f[keep], S_rough[i, i, keep].real, color=cols[i], lw=1, label=nm)
    axs[0].semilogy(f_s[(f_s >= F_LO) & (f_s <= F_HI)], S_smooth[0, 0, (f_s >= F_LO) & (f_s <= F_HI)].real,
                    color="0.5", lw=1, ls="--", label="front_vertical, smooth block")
    axs[0].set_xlabel("Hz"); axs[0].set_ylabel("g²/Hz"); axs[0].set_title("Auto-PSDs, rough block")
    axs[0].legend(fontsize=8); axs[0].grid(alpha=0.3, which="both")
    coh = np.abs(S_rough[0, 2]) ** 2 / (S_rough[0, 0].real * S_rough[2, 2].real)
    coh_vh = np.abs(S_rough[0, 1]) ** 2 / (S_rough[0, 0].real * S_rough[1, 1].real)
    axs[1].plot(f[keep], coh[keep], label="front_vert vs rear_vert")
    axs[1].plot(f[keep], coh_vh[keep], label="front_vert vs front_horz")
    axs[1].set_ylim(0, 1.05); axs[1].set_xlabel("Hz"); axs[1].set_title("Coherence, rough block")
    axs[1].legend(fontsize=8); axs[1].grid(alpha=0.3)
    ph = np.unwrap(np.angle(S_rough[0, 2]))
    axs[2].plot(f[keep], np.degrees(ph[keep]), label="measured phase")
    axs[2].plot(f[keep], -360 * f[keep] * DELAY_SAMPLES / FS, "k--", lw=0.8,
                label=f"pure delay {DELAY_SAMPLES / FS * 1000:.0f} ms")
    axs[2].set_xlabel("Hz"); axs[2].set_ylabel("deg"); axs[2].set_title("Phase front→rear vertical")
    axs[2].legend(fontsize=8); axs[2].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "psd_coherence_phase.png", dpi=120)

    print(json.dumps({k: v for k, v in meta.items() if k != "stats"}, indent=1))
    for nm, s in st.items():
        print(nm, {k: round(v, 3) for k, v in s.items()})


if __name__ == "__main__":
    main()
