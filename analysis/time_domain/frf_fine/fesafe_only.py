"""Re-run only the fe-safe PSD step for the fine-grid runs (OptiStruct results already in runs/)."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "doe"))
import doe_tool as D  # noqa: E402
D.TEMPLATE_FEM = HERE / "template_psd5_fine.fem"
D.RUNS = HERE / "runs"
rows = [{"run": 0, **{v: 2.0 for v, _ in D.VARIABLES}},
        {"run": 201, "P1_cradle": 1.6, **{v: 1.2 for v, _ in D.VARIABLES[1:]}}]
for r in rows:
    i = r["run"]
    D.run_fesafe(i, D.run_dir(i) / "run_fesafe.bat")
    wl, we, _ = D.parse_fatigue_log(D.run_dir(i) / "fatigue.log")
    st = D.load_status(i); st.update(stage="done", min_life_repeats=wl, worst_element=we); D.save_status(i, st)
    print(i, wl, we, flush=True)
D.collect(rows, "frf_fine_results.csv")
