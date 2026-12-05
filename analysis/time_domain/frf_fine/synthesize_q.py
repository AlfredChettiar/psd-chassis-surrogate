"""Time histories of the modal coordinates with exactly the PSD solution's dynamics.

q_i(t) = IFFT( sum_c H_ci(f) X_c(f) ), with H_ci the OptiStruct modal frequency response (fine 0.02 Hz grid,
GE structural damping, large-mass method) of mode i to channel c at 1 g, and X_c the FFT of the 90 s, 4-channel
g signal (1 repeat). Outside 0.5-100 Hz the response is set to zero, as in the PSD run. The FFT treats the signal
as periodic, i.e. the steady-state response to the signal repeated end to end -- which is what "repeats" means.

Writes <name>_synth/q_mode01..13.txt and loading.ldf, referencing the modal stresses of the same OptiStruct run
(eigenvector signs must come from the run that produced H).
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent.parent
WIN = "C:/Users/alfre/Projects/SAE_Paper/psd-chassis-surrogate/analysis/time_domain"
FS, BAND = 512.0, (0.5, 100.0)


def read_frf(p):
    lines = Path(p).read_text().splitlines()
    data, f, i = {}, None, 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("$FREQUENCY"):
            f = float(ln.split("=")[1]); data[f] = {}; i += 1; continue
        if ln.startswith("$") or ln.startswith("-CONT-"):
            i += 1; continue
        p_ = ln.split()
        data[f][int(p_[0])] = float(p_[2]) + 1j * float(lines[i + 2].split()[1])
        i += 4
    fr = np.array(sorted(data))
    return fr, np.array([[data[x][m] for m in range(1, 14)] for x in fr])


def main(name, run):
    rd = HERE / "runs" / f"run_{run:03d}"
    x = np.loadtxt(ROOT / "signals" / "out" / "pave_4laps_4ch.csv", delimiter=",", skiprows=1)[:, 1:]
    n = len(x)
    f = np.fft.rfftfreq(n, 1 / FS)
    X = np.fft.rfft(x, axis=0)
    band = (f >= BAND[0]) & (f <= BAND[1])
    Qf = np.zeros((len(f), 13), complex)
    for c in range(4):
        fr, H = read_frf(rd / "mpf" / f"run_{run:03d}_{c + 1}.pch")
        Hi = np.array([np.interp(f[band], fr, H[:, m].real) + 1j * np.interp(f[band], fr, H[:, m].imag)
                       for m in range(13)]).T
        Qf[band] += Hi * X[band, c][:, None]
    q = np.fft.irfft(Qf, n, axis=0)
    out = HERE.parent / f"{name}_synth"
    out.mkdir(exist_ok=True)
    t = np.arange(n) / FS
    np.savetxt(out / "modal_coordinates.csv", np.column_stack([t, q]), delimiter=",", fmt="%.6e",
               header="time_s," + ",".join(f"q{m}" for m in range(1, 14)), comments="")
    for m in range(1, 14):
        np.savetxt(out / f"q_mode{m:02d}.txt", q[:, m - 1], fmt="%.6e")
    lines = ["# fe-safe loading: modal superposition, q(t) synthesised from the PSD run's own FRFs (same damping)",
             "# 90 s rough/smooth pave = 1 repeat (4 laps); datasets 1-13 = modes 1-13 of run_%03d.op2" % run, "",
             "INIT", "END", "", "BLOCK n=1"]
    lines += [f"lh={WIN}/{name}_synth/q_mode{m:02d}.txt, signum=1, ds={m}" for m in range(1, 14)]
    lines.append("END")
    (out / "loading.ldf").write_bytes(("\r\n".join(lines) + "\r\n").encode())
    print(name, "q rms:", " ".join(f"{v:.2e}" for v in q.std(0)))


if __name__ == "__main__":
    main("baseline", 0)
    main("optimum", 201)
