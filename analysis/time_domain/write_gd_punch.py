"""Write <name>_fesafe/<name>_gd.pch: the transient punch with each modal coordinate replaced by its 0.5-100 Hz
band-limited version (from modal_histories.py), element stresses dropped. fe-safe reads it as the
'generalized displacement' file of File > FEA Solutions > Open FE Model for Modal Transient Analysis."""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
for name in sys.argv[1:] or ["baseline", "optimum"]:
    Qf = np.loadtxt(HERE / f"{name}_fesafe" / "modal_coordinates.csv", delimiter=",", skiprows=1)[:, 1:]
    out, mode, k = [], None, 0
    with open(HERE / f"{name}_tran.pch", newline="") as f:
        for ln in f:
            if ln.startswith("$ELEMENT") or (ln.startswith("$STRESS")):
                break
            if ln.startswith("$POINT ID"):
                mode, k = int(ln.split("=")[1].split()[0]), 0
                out.append(ln); continue
            if ln.startswith("$") or ln.startswith("-CONT-") or mode is None:
                out.append(ln); continue
            # data line: [0:16] time, " M", then 3 fields of 18 chars ([18:36] = q)
            out.append(ln[:18] + f"{Qf[k, mode - 1]:18.6E}" + ln[36:])
            k += 1
    # drop trailing header lines of the stress section that were read before the break
    while out and out[-1].startswith("$") and not out[-1].startswith("$POINT"):
        out.pop()
    (HERE / f"{name}_fesafe" / f"{name}_gd.pch").write_bytes("".join(out).encode())
    print(name, len(out), "lines")
