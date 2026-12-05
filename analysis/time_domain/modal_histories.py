"""
Time-domain validation, part 2: turn the OptiStruct modal-transient punch into fe-safe inputs.

Reads <name>_tran.pch (SDISPLACEMENT = modal coordinates q_i(t), one "$POINT ID = i" block per mode, and the
CQUAD4 stress history of the check element) and writes, per design, into <name>_fesafe/:

    q_mode05.txt ... q_mode13.txt   one value per line, 512 Hz, 46080 points (= 90 s = 1 repeat)
    loading.ldf                     scale-and-combine block: sum over elastic modes of q_i(t) x modal stress dataset i
    modal_coordinates.csv           all 13 q_i(t) with a time column (for plots)
    check_element_<id>.csv          OptiStruct's own stress history at the check element (z1/z2 sx, sy, txy, vM)

All 13 modes are kept, as in the PSD run. Each q_i(t) is band-limited to 0.5-100 Hz (cubic detrend, mirror extension, FFT, zero phase), the same
band as the PSD matrix and the frequency-response solution. This matters for modes 3 and 4 (0.001 and 0.01 Hz: the
1e5 t wheel masses moving on the 100 N/mm suspension springs). In the time solution their coordinates also carry
the drift and offset of the double-integrated input (|q| ~ 1e5-1e6), which the PSD never sees; left in, it adds a
spurious ~2000 MPa static stress at the hot spot. Inside the band, modes 3-4 carry most of the hot-spot stress
(quasi-static load through the suspension), so they cannot simply be dropped.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODES = range(1, 14)            # all 13 modes, as in the PSD run
BAND = (0.5, 100.0)            # Hz, same band as the PSD
FS = 512.0
WIN_HERE = "C:/Users/alfre/Projects/SAE_Paper/psd-chassis-surrogate/analysis/time_domain"   # fe-safe wants forward slashes


def read_punch(path: Path):
    modes, elem, cur, kind, rec = {}, {}, None, None, []
    with open(path) as f:
        for ln in f:
            if ln.startswith("$"):
                if ln.startswith("$POINT ID"):
                    cur, kind = int(ln.split("=")[1].split()[0]), "q"
                    modes[cur] = []
                elif ln.startswith("$ELEMENT ID"):
                    cur, kind = int(ln.split("=")[1].split()[0]), "s"
                    elem[cur] = []
                continue
            if kind == "q":
                if not ln.startswith("-CONT-"):
                    p = ln.split()
                    modes[cur].append((float(p[0]), float(p[2])))          # time, 'M', q, 0, 0
            elif kind == "s":
                vals = ln.replace("-CONT-", " ").split()
                if not ln.startswith("-CONT-"):
                    if rec:
                        elem[cur].append(rec)
                    rec = [float(v) for v in vals]
                else:
                    rec += [float(v) for v in vals]
    if rec:
        elem[cur].append(rec)
    q = {m: np.array(v) for m, v in modes.items()}
    s = {e: np.array([r for r in v if len(r) == 17]) for e, v in elem.items()}
    return q, s


def band_limit(t, Q):
    """Remove a cubic trend, mirror-extend (no wrap-around jump), zero the FFT outside BAND, keep the first half."""
    n = len(t)
    tt = (t - t.mean()) / (t.max() - t.mean())
    V = np.vander(tt, 4)
    Qd = Q - V @ np.linalg.lstsq(V, Q, rcond=None)[0]
    X = np.vstack([Qd, Qd[::-1]])
    f = np.fft.rfftfreq(2 * n, 1 / FS)
    F = np.fft.rfft(X, axis=0)
    F[(f < BAND[0]) | (f > BAND[1])] = 0.0
    return np.fft.irfft(F, 2 * n, axis=0)[:n]


def main(name: str):
    """name = "baseline" (reads baseline_tran.pch) or "baseline:GE" (reads baseline_tranGE.pch -> baseline_GE_fesafe/)."""
    name, _, tag = name.partition(":")
    q, s = read_punch(HERE / f"{name}_tran{tag}.pch")
    name = f"{name}_{tag}" if tag else name
    out = HERE / f"{name}_fesafe"
    out.mkdir(exist_ok=True)
    t = q[1][:, 0]
    Q = np.column_stack([q[m][:, 1] for m in sorted(q)])
    Qf = band_limit(t, Q)
    hdr = "time_s," + ",".join(f"q{m}" for m in sorted(q))
    np.savetxt(out / "modal_coordinates_raw.csv", np.column_stack([t, Q]), delimiter=",", fmt="%.6e", header=hdr,
               comments="")
    np.savetxt(out / "modal_coordinates.csv", np.column_stack([t, Qf]), delimiter=",", fmt="%.6e", header=hdr,
               comments="")
    for m in MODES:
        np.savetxt(out / f"q_mode{m:02d}.txt", Qf[:, m - 1], fmt="%.6e")
    lines = ["# fe-safe loading: modal superposition of the OptiStruct modal-transient response",
             "# 90 s rough/smooth pave = 1 repeat (4 laps); datasets 1-13 = modes 1-13 of the op2", "",
             "INIT", "END", "", "BLOCK n=1"]
    lines += [f"lh={WIN_HERE}/{name}_fesafe/q_mode{m:02d}.txt, signum=1, ds={m}" for m in MODES]
    lines.append("END")
    (out / "loading.ldf").write_text("\r\n".join(lines) + "\r\n")
    for e, a in s.items():
        cols = "time_s,z1,sx1,sy1,txy1,angle1,major1,minor1,vm1,z2,sx2,sy2,txy2,angle2,major2,minor2,vm2"
        np.savetxt(out / f"check_element_{e}.csv", a, delimiter=",", fmt="%.6e", header=cols, comments="")
    print(f"{name}: {len(t)} steps, t = {t[0]:.4f}..{t[-1]:.4f} s")
    for m in sorted(q):
        print(f"  mode {m:2d}: raw rms {Q[:, m - 1].std():.3e} mean {Q[:, m - 1].mean():+.3e} | "
              f"band-limited rms {Qf[:, m - 1].std():.3e}")
    for e, a in s.items():
        print(f"  element {e}: {len(a)} steps, vM max z1 {a[:, 8].max():.1f} z2 {a[:, 16].max():.1f} MPa, "
              f"rms sx1 {a[:, 2].std():.1f} sy1 {a[:, 3].std():.1f} sx2 {a[:, 10].std():.1f} sy2 {a[:, 11].std():.1f}")


if __name__ == "__main__":
    for n in sys.argv[1:] or ["baseline", "optimum"]:
        main(n)
