"""Frequency-resolution check and input for the time-domain comparison.

Same baseline deck, only the frequency grid changes: FREQ1 0.5 Hz steps -> 0.02 Hz steps (0.5-100 Hz), FREQ4 kept.
Runs OptiStruct + fe-safe PSD (Dirlik) for the baseline (run 0) and the optimum (run 201) with doe_tool's own steps.
The fine-grid modal FRFs (mpf/*.pch) are then used by synthesize_q.py to build time histories with exactly the same
damping as the PSD solution.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "doe"))
import doe_tool as D  # noqa: E402

D.TEMPLATE_FEM = HERE / "template_psd5_fine.fem"
D.RUNS = HERE / "runs"
rows = [{"run": 0, **{v: 2.0 for v, _ in D.VARIABLES}},
        {"run": 201, "P1_cradle": 1.6, **{v: 1.2 for v, _ in D.VARIABLES[1:]}}]
D.run_all(rows, [0, 201], 6, False, "frf_fine_results.csv")
