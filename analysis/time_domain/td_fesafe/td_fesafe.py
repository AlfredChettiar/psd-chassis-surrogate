"""Time-domain fatigue in fe-safe (batch): modal superposition of q_i(t) x modal stresses, rainflow on the critical
plane, Miner. Runs every case in CASES and writes td_results.csv.

The settings file is generated from td_template_batch.stlx (the DOE's batch-proven PSD settings, which also
list every item's life): PSD inputs removed, loading switched to the LDF, group list and materials replaced.
Group/algorithm names (NormalStress/None, NormalStrain/Morrow) were taken from a GUI-built job (td_template_from_gui.stlx).

Usage (Windows, HyperWorks python):  python td_fesafe.py [case ...]
"""
import csv, re, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TD = HERE.parent
FESAFE_CL = r"C:\SIMULIA\EstProducts\2020\win_b64\code\bin\fe-safe_cl.exe"
GROUPS = []   # whole model in the Default group (op2 property groups are not extracted in batch mode)
PID_NAMES = {2: "rh_cradle_tube", 4: "lh_cradle_tube", 9: "cradle_cross_tube_4", 11: "cradle_end_cross_3", 14: "weld"}
FF = TD / "frf_fine" / "runs"
CASES = {   # name: (op2 with modal stresses, LDF, algorithm, mean-stress correction)
    "baseline_synth_SN":   (FF / "run_000" / "run_000.op2", TD / "baseline_synth" / "loading.ldf", "NormalStress", "None"),
    "baseline_synth_EN":   (FF / "run_000" / "run_000.op2", TD / "baseline_synth" / "loading.ldf", "NormalStrain", "Morrow"),
    "optimum_synth_SN":    (FF / "run_201" / "run_201.op2", TD / "optimum_synth" / "loading.ldf", "NormalStress", "None"),
    "optimum_synth_EN":    (FF / "run_201" / "run_201.op2", TD / "optimum_synth" / "loading.ldf", "NormalStrain", "Morrow"),
    "baseline_mtran_SN":   (TD / "baseline_tran.op2", TD / "baseline_fesafe" / "loading.ldf", "NormalStress", "None"),
    "optimum_mtran_SN":    (TD / "optimum_tran.op2", TD / "optimum_fesafe" / "loading.ldf", "NormalStress", "None"),
    # OptiStruct modal transient with the PSD deck's own damping (GE via PARAM,W4), raw signal
    "baseline_mtranGE_SN": (TD / "baseline_tranGE.op2", TD / "baseline_GE_fesafe" / "loading.ldf", "NormalStress", "None"),
    "optimum_mtranGE_SN":  (TD / "optimum_tranGE.op2", TD / "optimum_GE_fesafe" / "loading.ldf", "NormalStress", "None"),
    "baseline_mtranGE_EN": (TD / "baseline_tranGE.op2", TD / "baseline_GE_fesafe" / "loading.ldf", "NormalStrain", "Morrow"),
    "optimum_mtranGE_EN":  (TD / "optimum_tranGE.op2", TD / "optimum_GE_fesafe" / "loading.ldf", "NormalStrain", "Morrow"),
}


def fwd(p):
    return str(p).replace("\\", "/")


def make_stlx(op2, ldf, alg, msc, out_op2, fer):
    """Settings file from the DOE's batch-proven PSD template: PSD inputs removed, LDF loading, groups replaced."""
    s = (HERE / "td_template_batch.stlx").read_text()
    s = re.sub(r'\s*<group name="psd">\s*<array size="4" name="modal participation factor files">.*?'
               r'<boolean name="single source and MPF file">false</boolean>\s*</group>', "", s, count=1, flags=re.S)
    s = s.replace("{OP2}", fwd(op2)).replace("{OUT}", fwd(out_op2)).replace("{FER}", fwd(fer))
    s = re.sub(r'(<file name="loading file">)[^<]*(</file>)', lambda m: m.group(1) + fwd(ldf) + m.group(2), s)
    m = re.search(r'(<array size=")\d+(" name="materials">)(\s*<entry index="0">.*?</entry>)(\s*</array>)', s, re.S)
    entry = m.group(3)
    entries = "".join(entry.replace('<entry index="0">', f'<entry index="{k}">') for k in range(len(GROUPS) + 1))
    s = s[:m.start()] + m.group(1) + str(len(GROUPS) + 1) + m.group(2) + entries + m.group(4) + s[m.end():]
    def grp(k, name, a, c):
        return (f'\n                    <entry index="{k}">\n                        <group name="group">\n'
                f'                            <string name="number">{k}</string>\n'
                f'                            <string name="group name">{name}</string>\n'
                f'                            <string name="display name">{name}</string>\n'
                f'                            <string name="algorithm">{a}</string>\n'
                f'                            <string name="mean stress correction">{c}</string>\n'
                f'                            <integer name="subgroup">0</integer>\n'
                f'                        </group>\n                    </entry>')
    body = grp(0, "Default", alg, msc) + "".join(grp(k, g, alg, msc) for k, g in enumerate(GROUPS, 1))
    s, n = re.subn(r'<array size="\d+" name="groups">.*?</array>',
                   f'<array size="{len(GROUPS) + 1}" name="groups">{body}\n                </array>', s, count=1, flags=re.S)
    assert n == 1 and "{" not in s.replace("{OP2}", ""), "template substitution failed"
    return s


ITEM_RE = re.compile(r"^\s*e(\d+)\.\d+:(\d)\s+([0-9.eE+-]+)\s", re.M)


def element_pids():
    pid, fem = {}, TD / "baseline_tran.fem"
    for ln in open(fem, errors="replace"):
        if ln.startswith(("CQUAD4", "CTRIA3")):
            pid[int(ln[8:16])] = int(ln[16:24])
    return pid


def run(name):
    op2, ldf, alg, msc = CASES[name]
    d = HERE / name
    d.mkdir(exist_ok=True)
    out, fer, log = d / "fatigue_results.op2", d / "fesafe.fer", d / "fatigue.log"
    (d / "run.stlx").write_text(make_stlx(op2, ldf, alg, msc, out, fer))
    for f in (log, out):
        if f.exists():
            f.unlink()
    t0 = time.time()
    cmd = [FESAFE_CL, "-s", "-p", str(d / "fesafe_project"), "-o", f"j={op2}", f"b={d / 'run.stlx'}",
           f"o={out}", f"log={log}"]
    with open(d / "fesafe_console.txt", "w") as con:
        subprocess.run(cmd, stdout=con, stderr=subprocess.STDOUT, cwd=d)
    txt = log.read_text(errors="replace") if log.exists() else ""
    m = re.search(r"Worst Life-Repeats\s*:\s*([0-9.eE+-]+)\s*\n\s*at Element\s*(\d+)", txt)
    if not m:
        print(f"{name}: FAILED, see {d / 'fesafe_console.txt'}", flush=True)
        return None
    return name, float(m.group(1)), int(m.group(2)), round(time.time() - t0, 1), txt


def main():
    names = sys.argv[1:] or list(CASES)
    pid = element_pids()
    rows = []
    for n in names:
        r = run(n)
        if not r:
            continue
        name, wl, we, sec, txt = r
        per = {}
        for e, _, v in ITEM_RE.findall(txt):
            p = pid.get(int(e))
            if p in PID_NAMES and float(v) > 0:
                per[p] = min(per.get(p, float("inf")), float(v))
        row = {"case": name, "min_life_repeats": wl, "min_life_laps": 4 * wl, "worst_element": we,
               "worst_pid": pid.get(we), "fesafe_s": sec, **{f"life_{PID_NAMES[p]}": per.get(p, "") for p in PID_NAMES}}
        rows.append(row)
        print(f"{name}: {wl:.1f} repeats = {4 * wl:.0f} laps at e{we} ({sec} s)", flush=True)
    if rows:
        out = HERE / "td_results.csv"
        old = list(csv.DictReader(open(out))) if out.exists() else []
        keep = [o for o in old if o["case"] not in {r["case"] for r in rows}]
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            for r in keep + rows:
                w.writerow({k: r.get(k, "") for k in rows[0]})


if __name__ == "__main__":
    main()
