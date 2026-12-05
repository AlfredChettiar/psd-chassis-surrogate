"""
DOE driver: thickness DOE -> OptiStruct (modal FRF, large-mass method) -> fe-safe PSD (Dirlik) -> results matrix.

Standard library only, so it runs with the Python bundled with HyperWorks:
    "C:\\Program Files\\Altair\\2026.1\\common\\python\\python3.10\\win64\\python.exe" doe_tool.py <command>

Commands
    build                 write doe_matrix.csv (run 0 = baseline, runs 1..N = optimised Latin hypercube)
    run [--runs 0-10] [--nt 10] [--cleanup]
                          solve the listed runs (default: all not yet completed); resumable
    collect               parse all fatigue logs -> doe_results.csv
    --matrix verify_matrix.csv   run/collect/status another thickness list (e.g. the optimiser's
                          verification candidates, runs 201..) -> verify_results.csv
    status                one line per run

Per run (folder runs/run_XXX):
    run_XXX.fem           template deck with PSHELL T replaced
    run_XXX.op2 / .pch    OptiStruct modal stresses (subcase 5) + generalized displacements (subcases 1-4)
    mpf/run_XXX_{1..4}.pch  punch split per load channel (fe-safe needs one file per channel)
    run.stlx, run_fesafe.bat  fe-safe definition and batch file (invoked by this tool)
    fatigue.log, fatigue_results.op2  fe-safe log (all item lives) and life/damage contours
    status.json           stage, timings, summary
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
TEMPLATES = HERE / "templates"
RUNS = HERE / "runs"
TEMPLATE_FEM = TEMPLATES / "template_psd5.fem"        # baseline large-mass PSD deck
TEMPLATE_STLX = TEMPLATES / "template_run.stlx"       # fe-safe definition with {PLACEHOLDERS}
PSD_FILE = TEMPLATES / "rough_pave_4ch.psd"           # 4x4 rough-pave PSD matrix, exposure 80 s

OPTISTRUCT = r"C:\Program Files\Altair\2026.1\hwsolvers\scripts\optistruct.bat"
FESAFE_CL = r"C:\SIMULIA\EstProducts\2020\win_b64\code\bin\fe-safe_cl.exe"
DEFAULT_NT = 10

# Design variables (Word document "These are the parameterized tubes"); coupled tubes share a variable.
VARIABLES = [
    ("P1_cradle",       [2, 4]),   # rh_cradle_tube + lh_cradle_tube
    ("P2_support",      [3, 5]),   # cradle_rh_support_tube + cradle_lh_support_tube
    ("P3_spine",        [6]),
    ("P4_cross_1",      [7]),
    ("P5_cross_2",      [8]),
    ("P6_cross_4",      [9]),
    ("P7_end_cross_3",  [11]),
]
T_MIN, T_MAX, T_STEP = 1.2, 3.2, 0.1                  # mm (widened below the 2.0 mm baseline so thin designs can fail)
BASELINE_T = 2.0                                       # mm, all design tubes in the baseline model
N_RUNS = 100                                           # DOE runs in addition to run 0 (baseline)
SEED = 20261128
LHS_CANDIDATES = 3000                                  # maximin search effort

PID_NAMES = {1: "head_stock", 2: "rh_cradle_tube", 3: "cradle_rh_support_tube", 4: "lh_cradle_tube",
             5: "cradle_lh_support_tube", 6: "spine_tube", 7: "cradle_cross_tube_1", 8: "cradle_cross_tube_2",
             9: "cradle_cross_tube_4", 10: "cradle_support_tube_5", 11: "cradle_end_cross_3", 14: "weld"}
RHO_KG_PER_MM3 = 7.85e-6
LAPS_PER_REPEAT = 4                                    # 1 fe-safe repeat = 4 laps (80 s rough pave)
TARGET_LAPS = 100

# ----------------------------------------------------------------------------
# Template mesh: element -> PID, shell areas per PID, baseline thicknesses
# ----------------------------------------------------------------------------
_NUM = re.compile(r"^([+-]?\d*\.?\d*)([+-]\d+)$")


def nastran_float(s: str) -> float:
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        m = _NUM.match(s)                       # e.g. -2.961-8  ->  -2.961e-8
        if m:
            return float(f"{m.group(1)}e{m.group(2)}")
        raise


def read_template_mesh(fem: Path):
    grids, elems, pshell_t = {}, {}, {}
    with open(fem, "r", errors="replace") as f:
        for ln in f:
            if ln.startswith("GRID"):
                gid = int(ln[8:16])
                grids[gid] = (nastran_float(ln[24:32]), nastran_float(ln[32:40]), nastran_float(ln[40:48]))
            elif ln.startswith("CQUAD4") or ln.startswith("CTRIA3"):
                eid, pid = int(ln[8:16]), int(ln[16:24])
                nn = 4 if ln.startswith("CQUAD4") else 3
                nodes = [int(ln[24 + 8 * i: 32 + 8 * i]) for i in range(nn)]
                elems[eid] = (pid, nodes)
            elif ln.startswith("PSHELL"):
                pshell_t[int(ln[8:16])] = nastran_float(ln[24:32])
    return grids, elems, pshell_t


def tri_area(a, b, c):
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    w = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    return 0.5 * math.sqrt(sum(x * x for x in w))


def areas_by_pid(grids, elems):
    area = {}
    for pid, nodes in elems.values():
        p = [grids[n] for n in nodes]
        a = tri_area(p[0], p[1], p[2]) + (tri_area(p[0], p[2], p[3]) if len(p) == 4 else 0.0)
        area[pid] = area.get(pid, 0.0) + a
    return area


_MESH_CACHE = {}


def mesh_info():
    if "m" not in _MESH_CACHE:
        grids, elems, t0 = read_template_mesh(TEMPLATE_FEM)
        _MESH_CACHE["m"] = (elems, areas_by_pid(grids, elems), t0)
    return _MESH_CACHE["m"]


def masses(thk_by_pid: dict) -> tuple[float, float]:
    """(design-tube mass, all-shell frame mass) in kg."""
    _, area, t0 = mesh_info()
    design = {p for _, pids in VARIABLES for p in pids}
    m_design = sum(area[p] * thk_by_pid.get(p, t0[p]) * RHO_KG_PER_MM3 for p in design if p in area)
    m_all = sum(area[p] * thk_by_pid.get(p, t0[p]) * RHO_KG_PER_MM3 for p in area)
    return m_design, m_all


# ----------------------------------------------------------------------------
# DOE matrix
# ----------------------------------------------------------------------------
def snap(x: float) -> float:
    return round(T_MIN + round((x - T_MIN) / T_STEP) * T_STEP, 3)


def lhs(n, k, rng):
    cols = []
    for _ in range(k):
        perm = list(range(n))
        rng.shuffle(perm)
        cols.append([(perm[i] + rng.random()) / n for i in range(n)])
    return [[cols[j][i] for j in range(k)] for i in range(n)]


def min_dist(pts):
    best = float("inf")
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            d = sum((a - b) ** 2 for a, b in zip(pi, pts[j]))
            if d < best:
                best = d
    return math.sqrt(best)


def build_matrix(path: Path):
    rng = random.Random(SEED)
    k = len(VARIABLES)
    best, best_d = None, -1.0
    for _ in range(LHS_CANDIDATES):
        cand = lhs(N_RUNS, k, rng)
        d = min_dist(cand)
        if d > best_d:
            best, best_d = cand, d
    rows = [[0] + [BASELINE_T] * k]
    for i, u in enumerate(best, 1):
        rows.append([i] + [snap(T_MIN + ui * (T_MAX - T_MIN)) for ui in u])
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run"] + [v for v, _ in VARIABLES])
        w.writerows(rows)
    print(f"wrote {path.name}: {len(rows)} runs ({N_RUNS} LHS + baseline), {k} variables, "
          f"{T_MIN}-{T_MAX} mm, maximin distance (unit cube) {best_d:.3f}")


def read_matrix(path: Path):
    with open(path) as f:
        r = csv.DictReader(f)
        return [{"run": int(row["run"]), **{v: float(row[v]) for v, _ in VARIABLES}} for row in r]


def thk_by_pid(row) -> dict:
    out = {}
    for v, pids in VARIABLES:
        for p in pids:
            out[p] = row[v]
    return out


# ----------------------------------------------------------------------------
# Per-run steps
# ----------------------------------------------------------------------------
def run_dir(i: int) -> Path:
    return RUNS / f"run_{i:03d}"


def load_status(i):
    p = run_dir(i) / "status.json"
    return json.loads(p.read_text()) if p.exists() else {"run": i, "stage": "new"}


def save_status(i, st):
    (run_dir(i) / "status.json").write_text(json.dumps(st, indent=1))


def write_fem(i, row):
    d = run_dir(i)
    d.mkdir(parents=True, exist_ok=True)
    tp = thk_by_pid(row)
    out, changed = [], set()
    with open(TEMPLATE_FEM, "r", errors="replace") as f:
        for ln in f:
            if ln.startswith("PSHELL"):
                pid = int(ln[8:16])
                if pid in tp:
                    ln = ln[:24] + f"{tp[pid]:<8.3f}" + ln[32:]
                    changed.add(pid)
            out.append(ln)
    missing = set(tp) - changed
    if missing:
        raise RuntimeError(f"PSHELL cards not found for PIDs {sorted(missing)}")
    fem = d / f"run_{i:03d}.fem"
    fem.write_text("".join(out))
    return fem


def run_optistruct(i, nt):
    d = run_dir(i)
    fem = d / f"run_{i:03d}.fem"
    with open(d / "optistruct_console.txt", "w") as log:
        subprocess.run([OPTISTRUCT, fem.name, "-nt", str(nt)], cwd=d, stdout=log, stderr=subprocess.STDOUT,
                       shell=False, check=False)
    out = d / f"run_{i:03d}.out"
    txt = out.read_text(errors="replace") if out.exists() else ""
    if "ANALYSIS COMPLETED" not in txt:
        raise RuntimeError(f"OptiStruct did not complete, see {out.name}")
    for ext in (".op2", ".pch"):
        if not (d / f"run_{i:03d}{ext}").exists():
            raise RuntimeError(f"missing run_{i:03d}{ext}")


def split_pch(i):
    d = run_dir(i)
    src = d / f"run_{i:03d}.pch"
    (d / "mpf").mkdir(exist_ok=True)
    blocks, cur, hdr = {}, None, []
    with open(src, "r", errors="replace") as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if ln.startswith("$TITLE"):
                hdr, cur = [ln], None
                continue
            if ln.startswith("$"):
                hdr.append(ln)
                m = re.match(r"\$SUBCASE ID =\s*(\d+)", ln)
                if m:
                    cur = int(m.group(1))
                    blocks.setdefault(cur, []).extend(hdr[:-1] + [ln])
                    hdr = []
                elif cur is not None and ln.startswith("$FREQUENCY"):
                    blocks[cur].append(ln)
                continue
            if cur is not None and ln.strip():
                blocks[cur].append(ln)
    if sorted(blocks) != [1, 2, 3, 4]:
        raise RuntimeError(f"expected subcases 1-4 in punch file, found {sorted(blocks)}")
    paths = []
    for sc in (1, 2, 3, 4):
        p = d / "mpf" / f"run_{i:03d}_{sc}.pch"
        p.write_text("\n".join(blocks[sc]) + "\n")
        paths.append(p)
    return paths


def win(p: Path) -> str:
    return str(p).replace("\\", "/")


def write_fesafe_inputs(i, pch_paths):
    d = run_dir(i)
    s = TEMPLATE_STLX.read_text()
    rep = {
        "{OP2}": win(d / f"run_{i:03d}.op2"),
        "{PCH1}": win(pch_paths[0]), "{PCH2}": win(pch_paths[1]),
        "{PCH3}": win(pch_paths[2]), "{PCH4}": win(pch_paths[3]),
        "{PSD}": win(PSD_FILE),
        "{FER}": win(d / "fesafe.fer"),
        "{OUT}": win(d / "fatigue_results.op2"),
    }
    for k, v in rep.items():
        s = s.replace(k, v)
    (d / "run.stlx").write_text(s)
    proj = d / "fesafe_project"
    bat = (
        "@echo off\r\n"
        f"set FESAFE=\"{FESAFE_CL}\"\r\n"
        f"%FESAFE% -s -p \"{proj}\" -o j=\"{d / f'run_{i:03d}.op2'}\" mode=psd b=\"{d / 'run.stlx'}\" "
        f"o=\"{d / 'fatigue_results.op2'}\" log=\"{d / 'fatigue.log'}\" > \"{d / 'fesafe_console.txt'}\" 2>&1\r\n"
        f"echo EXITCODE=%ERRORLEVEL% >> \"{d / 'fesafe_console.txt'}\"\r\n"
    )
    (d / "run_fesafe.bat").write_text(bat, newline="")
    return d / "run_fesafe.bat"


def run_fesafe(i, bat):
    d = run_dir(i)
    for old in ("fatigue.log", "fatigue_results.op2"):
        if (d / old).exists():
            (d / old).unlink()
    if (d / "fesafe_project").exists():
        shutil.rmtree(d / "fesafe_project", ignore_errors=True)
    subprocess.run(["cmd", "/c", str(bat)], cwd=d, check=False)
    log = d / "fatigue.log"
    txt = log.read_text(errors="replace") if log.exists() else ""
    if "Worst Life-Repeats" not in txt:          # fe-safe_cl returns 1 even on success: judge by the log
        raise RuntimeError("fe-safe did not finish, see fatigue.log / fesafe_console.txt")


# ----------------------------------------------------------------------------
# Results
# ----------------------------------------------------------------------------
ITEM_RE = re.compile(r"^\s*e(\d+)\.\d+:(\d)\s+([0-9.eE+-]+)\s", re.M)


def parse_fatigue_log(log: Path):
    elems, _, _ = mesh_info()
    txt = log.read_text(errors="replace")
    m = re.search(r"Worst Life-Repeats\s*:\s*([0-9.eE+-]+)\s*\n\s*at Element\s*(\d+)", txt)
    worst_life = float(m.group(1)) if m else float("nan")
    worst_el = int(m.group(2)) if m else -1
    per_pid = {}
    for e, _surf, life in ITEM_RE.findall(txt):
        e, life = int(e), float(life)
        pid = elems.get(e, (None,))[0]
        if pid is None:
            continue
        if pid not in per_pid or life < per_pid[pid][0]:
            per_pid[pid] = (life, e)
    return worst_life, worst_el, per_pid


def collect(matrix, out_name="doe_results.csv"):
    pids = sorted(PID_NAMES)
    cols = (["run"] + [v for v, _ in VARIABLES] + ["mass_design_tubes_kg", "mass_frame_shells_kg",
            "min_life_repeats", "min_life_laps", "meets_target", "worst_element", "worst_pid"]
            + [f"life_{PID_NAMES[p]}" for p in pids] + [f"damage_{PID_NAMES[p]}" for p in pids]
            + ["optistruct_s", "fesafe_s", "status"])
    elems, _, _ = mesh_info()
    rows = []
    for row in matrix:
        i = row["run"]
        st = load_status(i)
        md, ma = masses(thk_by_pid(row))
        rec = {"run": i, **{v: row[v] for v, _ in VARIABLES},
               "mass_design_tubes_kg": round(md, 4), "mass_frame_shells_kg": round(ma, 4),
               "optistruct_s": st.get("optistruct_s", ""), "fesafe_s": st.get("fesafe_s", ""),
               "status": st.get("stage", "new")}
        log = run_dir(i) / "fatigue.log"
        if st.get("stage") == "done" and log.exists():
            wl, we, per = parse_fatigue_log(log)
            rec.update(min_life_repeats=wl, min_life_laps=wl * LAPS_PER_REPEAT,
                       meets_target=int(wl * LAPS_PER_REPEAT >= TARGET_LAPS),
                       worst_element=we, worst_pid=elems.get(we, ("",))[0])
            for p in pids:
                life = per.get(p, (math.inf, -1))[0]
                rec[f"life_{PID_NAMES[p]}"] = life if math.isfinite(life) else "inf"
                rec[f"damage_{PID_NAMES[p]}"] = (1.0 / life) if math.isfinite(life) and life > 0 else 0.0
        rows.append(rec)
    out = HERE / out_name
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    done = sum(1 for r in rows if r["status"] == "done")
    print(f"wrote {out.name}: {done}/{len(rows)} runs done")


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------
def parse_runs(spec, matrix):
    ids = [r["run"] for r in matrix]
    if not spec:
        return ids
    sel = set()
    for part in spec.split(","):
        if "-" in part:
            a, b = part.split("-")
            sel.update(range(int(a), int(b) + 1))
        else:
            sel.add(int(part))
    return [i for i in ids if i in sel]


def cleanup(i):
    d = run_dir(i)
    for name in (f"run_{i:03d}.op2", f"run_{i:03d}.h3d", f"run_{i:03d}.pch"):
        if (d / name).exists():
            (d / name).unlink()
    shutil.rmtree(d / "fesafe_project", ignore_errors=True)


def run_all(matrix, runs, nt, do_cleanup, out_name="doe_results.csv"):
    RUNS.mkdir(exist_ok=True)
    rows = {r["run"]: r for r in matrix}
    t_start = time.time()
    for n, i in enumerate(runs, 1):
        st = load_status(i) if run_dir(i).exists() else {"run": i, "stage": "new"}
        if st.get("stage") == "done":
            print(f"[{n}/{len(runs)}] run {i:03d}: already done, skipping")
            continue
        print(f"[{n}/{len(runs)}] run {i:03d}: " + " ".join(f"{v.split('_')[0]}={rows[i][v]:.1f}" for v, _ in VARIABLES))
        try:
            write_fem(i, rows[i])
            st = {"run": i, "stage": "optistruct", "thickness": {v: rows[i][v] for v, _ in VARIABLES}}
            save_status(i, st)
            t0 = time.time()
            run_optistruct(i, nt)
            st["optistruct_s"] = round(time.time() - t0, 1)
            st["stage"] = "fesafe"
            save_status(i, st)
            bat = write_fesafe_inputs(i, split_pch(i))
            t0 = time.time()
            run_fesafe(i, bat)
            st["fesafe_s"] = round(time.time() - t0, 1)
            wl, we, _ = parse_fatigue_log(run_dir(i) / "fatigue.log")
            st.update(stage="done", min_life_repeats=wl, worst_element=we)
            save_status(i, st)
            if do_cleanup:
                cleanup(i)
            el = time.time() - t_start
            print(f"    done: min life {wl:.1f} repeats = {wl * LAPS_PER_REPEAT:.0f} laps at e{we} "
                  f"(OS {st['optistruct_s']} s, fe-safe {st['fesafe_s']} s, elapsed {el / 60:.1f} min)")
        except Exception as exc:                                     # keep going with the next run
            st["stage"] = "failed"
            st["error"] = str(exc)
            save_status(i, st)
            print(f"    FAILED: {exc}")
    collect(matrix, out_name)


def status(matrix):
    for r in matrix:
        st = load_status(r["run"]) if run_dir(r["run"]).exists() else {"stage": "new"}
        extra = f"  life {st['min_life_repeats']:.1f} rep" if "min_life_repeats" in st else ""
        err = f"  ({st.get('error')})" if st.get("stage") == "failed" else ""
        print(f"run {r['run']:03d}: {st.get('stage')}{extra}{err}")


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["build", "run", "collect", "status"])
    ap.add_argument("--runs", default="", help="e.g. 0-5,12")
    ap.add_argument("--nt", type=int, default=DEFAULT_NT)
    ap.add_argument("--cleanup", action="store_true", help="delete solver op2/h3d/pch and fe-safe project after each run")
    ap.add_argument("--matrix", default="doe_matrix.csv",
                    help="thickness matrix to run (e.g. verify_matrix.csv from the optimiser, runs 201..)")
    a = ap.parse_args()
    mpath = HERE / a.matrix
    out_name = "doe_results.csv" if a.matrix == "doe_matrix.csv" else mpath.stem.replace("_matrix", "") + "_results.csv"
    if a.command == "build":
        build_matrix(HERE / "doe_matrix.csv")
        return
    matrix = read_matrix(mpath)
    if a.command == "run":
        run_all(matrix, parse_runs(a.runs, matrix), a.nt, a.cleanup, out_name)
    elif a.command == "collect":
        collect(matrix, out_name)
    else:
        status(matrix)


if __name__ == "__main__":
    main()
