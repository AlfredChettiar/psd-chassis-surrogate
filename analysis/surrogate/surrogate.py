"""
Step 8: surrogate models of fatigue life vs. tube thickness, validated by leave-one-out cross-validation.

Input : doe_results.csv (101 runs: run 0 = baseline, 1..100 = maximin LHS, 7 thickness variables 1.2-3.2 mm)
Targets: log10(life in repeats) of the three tubes that ever govern the 100-lap target
         (rh_cradle_tube, lh_cradle_tube, cradle_cross_tube_4) and of the overall minimum life.
         Lives reported as infinite are capped at fe-safe's 1e7-repeat cut-off (log10 = 7).
         Mass is linear in thickness and computed exactly from the shell areas (no surrogate needed).
Models : MLS  - moving least squares (the paper's ROM), Gaussian-weighted local quadratic fit, written here
         GP   - Gaussian process, Matern 5/2 with one length scale per variable (ARD)
         RBF  - thin-plate-spline radial basis interpolation with smoothing
         RSM  - quadratic response surface (ridge)
Outputs: out/loo_metrics.csv, out/loo_predictions.csv, out/surrogates.json (chosen model + settings),
         figures in out/fig_*.png
"""
from __future__ import annotations

import json
import warnings
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RBFInterpolator
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

VARS = ["P1_cradle", "P2_support", "P3_spine", "P4_cross_1", "P5_cross_2", "P6_cross_4", "P7_end_cross_3"]
LABEL = {"P1_cradle": "Cradle", "P2_support": "Support", "P3_spine": "Spine", "P4_cross_1": "Cross 1",
         "P5_cross_2": "Cross 2", "P6_cross_4": "Cross 4", "P7_end_cross_3": "End cross 3"}
T_MIN, T_MAX = 1.2, 3.2
LIFE_CAP = 1e7
TARGETS = {"rh_cradle": "life_rh_cradle_tube", "lh_cradle": "life_lh_cradle_tube",
           "cross_4": "life_cradle_cross_tube_4", "min_life": "min_life_repeats"}

# shell areas (mm^2) per PID from the template mesh; design variable -> PIDs
AREA = {1: 22605, 2: 147271, 3: 21862, 4: 147091, 5: 21860, 6: 62732, 7: 7031, 8: 13703, 9: 14212,
        10: 10475, 11: 19256, 14: 6939}
VAR_PIDS = {"P1_cradle": [2, 4], "P2_support": [3, 5], "P3_spine": [6], "P4_cross_1": [7], "P5_cross_2": [8],
            "P6_cross_4": [9], "P7_end_cross_3": [11]}
RHO = 7.85e-6  # kg/mm^3


def design_mass(t: np.ndarray) -> np.ndarray:
    """Design-tube mass in kg for thickness array (..., 7)."""
    t = np.atleast_2d(t)
    a = np.array([sum(AREA[p] for p in VAR_PIDS[v]) for v in VARS])
    return (t * a * RHO).sum(axis=1)


def load():
    d = pd.read_csv(HERE / "doe_results.csv")
    d = d[d.status == "done"].reset_index(drop=True)
    X = d[VARS].to_numpy(float)
    Y = {}
    for k, col in TARGETS.items():
        v = pd.to_numeric(d[col].replace("inf", np.inf)).to_numpy(float)
        Y[k] = np.log10(np.minimum(v, LIFE_CAP))
    return d, X, Y


def scale(X):
    return (X - T_MIN) / (T_MAX - T_MIN)


# ----------------------------------------------------------------------------- basis
def basis(U, kind):
    U = np.atleast_2d(U)
    cols = [np.ones(len(U))] + [U[:, j] for j in range(U.shape[1])]
    if kind in ("diag", "full"):
        cols += [U[:, j] ** 2 for j in range(U.shape[1])]
    if kind == "full":
        cols += [U[:, i] * U[:, j] for i, j in combinations(range(U.shape[1]), 2)]
    return np.column_stack(cols)


# ----------------------------------------------------------------------------- models
class MLS:
    """Moving least squares: at each query point solve a weighted LSQ fit with Gaussian weights."""

    def __init__(self, h=0.6, kind="full", ridge=1e-6):
        self.h, self.kind, self.ridge = h, kind, ridge

    def fit(self, U, y):
        self.U, self.y, self.B = U, y, basis(U, self.kind)
        return self

    def predict(self, Uq):
        Uq = np.atleast_2d(Uq)
        Bq = basis(Uq, self.kind)
        out = np.empty(len(Uq))
        for i, u in enumerate(Uq):
            d2 = ((self.U - u) ** 2).sum(axis=1)
            w = np.exp(-d2 / self.h ** 2)
            BW = self.B * w[:, None]
            A = BW.T @ self.B + self.ridge * np.eye(self.B.shape[1])
            c = np.linalg.solve(A, BW.T @ self.y)
            out[i] = Bq[i] @ c
        return out


class RSM:
    def __init__(self, alpha=1e-3, kind="full"):
        self.alpha, self.kind = alpha, kind

    def fit(self, U, y):
        B = basis(U, self.kind)
        self.c = np.linalg.solve(B.T @ B + self.alpha * np.eye(B.shape[1]), B.T @ y)
        return self

    def predict(self, Uq):
        return basis(Uq, self.kind) @ self.c


class RBF:
    def __init__(self, smoothing=1e-3):
        self.s = smoothing

    def fit(self, U, y):
        self.m = RBFInterpolator(U, y, kernel="thin_plate_spline", smoothing=self.s, degree=1)
        return self

    def predict(self, Uq):
        return self.m(np.atleast_2d(Uq))


class GP:
    def __init__(self, kernel=None, optimize=True):
        self.kernel, self.optimize = kernel, optimize

    def fit(self, U, y):
        k = self.kernel or (ConstantKernel(1.0, (1e-3, 1e3)) * Matern(length_scale=[0.5] * U.shape[1],
                                                                        length_scale_bounds=(1e-2, 1e2), nu=2.5)
                            + WhiteKernel(1e-4, (1e-8, 1e-1)))
        self.m = GaussianProcessRegressor(kernel=k, normalize_y=True, n_restarts_optimizer=3 if self.optimize else 0,
                                          optimizer="fmin_l_bfgs_b" if self.optimize else None, random_state=0)
        self.m.fit(U, y)
        return self

    def predict(self, Uq, return_std=False):
        return self.m.predict(np.atleast_2d(Uq), return_std=return_std)


# ----------------------------------------------------------------------------- LOO
def loo(make, U, y):
    pred = np.empty(len(y))
    for i in range(len(y)):
        m = np.ones(len(y), bool)
        m[i] = False
        pred[i] = make().fit(U[m], y[m]).predict(U[i:i + 1])[0]
    return pred


def metrics(y, p):
    r = y - p
    return dict(R2=1 - (r ** 2).sum() / ((y - y.mean()) ** 2).sum(), RMSE=np.sqrt((r ** 2).mean()),
                MAE=np.abs(r).mean(), MaxAbs=np.abs(r).max())


def tune_and_loo(U, y):
    """Small grid search of each model's main setting by LOO RMSE, return best LOO predictions per model."""
    res = {}
    grids = {
        "MLS": [dict(h=h, kind=k) for h in (0.35, 0.5, 0.7, 1.0, 1.5) for k in ("diag", "full")],
        "RSM": [dict(alpha=a, kind=k) for a in (1e-4, 1e-2, 1e-1) for k in ("diag", "full")],
        "RBF": [dict(smoothing=s) for s in (1e-4, 1e-2, 1e-1, 1.0)],
    }
    cls = {"MLS": MLS, "RSM": RSM, "RBF": RBF}
    for name, grid in grids.items():
        best = None
        for g in grid:
            p = loo(lambda: cls[name](**g), U, y)
            m = metrics(y, p)
            if best is None or m["RMSE"] < best[1]["RMSE"]:
                best = (g, m, p)
        res[name] = best
    # GP: optimise hyper-parameters on all data, then LOO with those hyper-parameters fixed
    full = GP().fit(U, y)
    k = full.m.kernel_
    p = loo(lambda: GP(kernel=k, optimize=False), U, y)
    res["GP"] = ({"kernel": str(k)}, metrics(y, p), p)
    return res


def main():
    d, X, Y = load()
    U = scale(X)
    rows, preds, chosen = [], {"run": d.run}, {}
    for tname, y in Y.items():
        res = tune_and_loo(U, y)
        for mname, (g, m, p) in res.items():
            rows.append(dict(target=tname, model=mname, **{k: round(v, 4) for k, v in m.items()},
                             life_factor_rmse=round(10 ** m["RMSE"], 3), settings=json.dumps(g)))
            preds[f"{tname}_{mname}"] = p
        preds[f"{tname}_FE"] = y
        best = min(res, key=lambda k: res[k][1]["RMSE"])
        chosen[tname] = dict(model=best, settings=res[best][0], **{k: float(v) for k, v in res[best][1].items()})
        print(f"{tname:9s} " + "  ".join(f"{k}: R2 {v[1]['R2']:.3f} RMSE {v[1]['RMSE']:.3f}" for k, v in res.items())
              + f"   -> best {best}")
    pd.DataFrame(rows).to_csv(OUT / "loo_metrics.csv", index=False)
    pd.DataFrame(preds).to_csv(OUT / "loo_predictions.csv", index=False)
    # mass check: exact formula vs DOE column
    merr = np.abs(design_mass(X) - d.mass_design_tubes_kg.to_numpy()).max()
    chosen["_mass"] = dict(model="exact linear (shell area x t x rho)", max_abs_error_kg=float(merr))
    (OUT / "surrogates.json").write_text(json.dumps(chosen, indent=1))
    print(f"mass formula max error vs DOE: {merr:.2e} kg")


if __name__ == "__main__":
    main()
