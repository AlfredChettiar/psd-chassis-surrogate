"""Boundary-condition check: baseline PSD run with the front-axle pitch rotation (RY at node 62872) released.

The fixed baseline holds RY at the front wheel node (SPC 2456) and frees it at the rear (SPC 246). This run frees it
at both, so the frame can pitch between the two wheel inputs, and repeats the baseline OptiStruct + fe-safe PSD run.
Results -> ../doe/bc_check_results.csv and runs/run_000/.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "doe"))
import doe_tool as D  # noqa: E402

D.TEMPLATE_FEM = HERE / "template_front_ry_free.fem"
D.RUNS = HERE / "runs"
row = {"run": 0, **{v: 2.0 for v, _ in D.VARIABLES}}
D.run_all([row], [0], 6, False, "bc_check_results.csv")
