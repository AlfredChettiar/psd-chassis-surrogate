"""
Step 9: minimum-mass gauge optimisation on the GP surrogates, then a candidate list for FE verification.

Problem : minimise design-tube mass m(t) (exact, linear in t)
          subject to  log10 life_k(t) - 2*sigma_k(t) >= log10(L_req)   for k in {rh_cradle, lh_cradle, cross_4}
                      and the same on the overall minimum-life GP (belt and braces)
          t_i in {1.2, 1.3, ..., 3.2} mm (sheet gauges in 0.1 mm steps)
          L_req = 25 repeats = 100 laps (the target)
          sigma = GP predictive standard deviation, so each constraint is a ~97.5 % one-sided lower bound.
Solver  : scipy differential_evolution with integer variables (t = 1.2 + 0.1*k, k = 0..20) and a penalty;
          repeated from 5 seeds, best feasible kept.
Pareto  : same problem for L_req from 25 to 2000 repeats -> mass vs. required life front.
Output  : out/optimum.json, out/pareto.csv, out/verify_matrix.csv (runs 201.. for doe_tool.py)
"""
import json

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution

import surrogate as S

OUT = S.OUT
CON = ["rh_cradle", "lh_cradle", "cross_4", "min_life"]
K_SIGMA = 2.0
d, X, Y = S.load()
U = S.scale(X)
GPS = {k: S.GP().fit(U, Y[k]) for k in CON}
A = np.array([sum(S.AREA[p] for p in S.VAR_PIDS[v]) for v in S.VARS]) * S.RHO   # kg per mm
BASE = np.full(7, 2.0)


def k2t(k):
    return np.round(1.2 + 0.1 * np.asarray(k), 1)


def life_bounds(t):
    u = S.scale(np.atleast_2d(t))
    out = {}
    for k, g in GPS.items():
        mu, sd = g.predict(u, return_std=True)
        out[k] = (mu, sd)
    return out


def solve(L_req, seeds=(1, 2, 3, 4, 5)):
    lim = np.log10(L_req)

    def f(k):                                   # vectorised: k has shape (7, S)
        t = k2t(np.atleast_2d(k.T))
        lb = life_bounds(t)
        viol = sum(np.maximum(0.0, lim - (mu - K_SIGMA * sd)) for mu, sd in lb.values())
        return t @ A + 50.0 * viol

    best = None
    for s in seeds:
        r = differential_evolution(f, [(0, 20)] * 7, integrality=[True] * 7, seed=s, popsize=30, maxiter=300,
                                   tol=1e-8, mutation=(0.5, 1.0), recombination=0.7, polish=False, vectorized=True, updating='deferred')
        t = k2t(r.x)
        lb = life_bounds(t)
        feas = all(mu[0] - K_SIGMA * sd[0] >= lim - 1e-9 for mu, sd in lb.values())
        if feas and (best is None or A @ t < A @ best - 1e-9):
            best = t
    return best


def describe(t):
    lb = life_bounds(t)
    return {"thickness_mm": dict(zip(S.VARS, map(float, t))), "mass_kg": float(A @ t),
            **{f"pred_log10_{k}": float(mu[0]) for k, (mu, sd) in lb.items()},
            **{f"sigma_{k}": float(sd[0]) for k, (mu, sd) in lb.items()},
            "pred_min_life_repeats": float(10 ** min(lb[k][0][0] for k in CON[:3])),
            "pred_min_life_laps": float(4 * 10 ** min(lb[k][0][0] for k in CON[:3]))}


def main():
    opt = solve(25)
    res = {"baseline": describe(BASE), "optimum_100_laps": describe(opt)}
    res["mass_saving_pct"] = 100 * (1 - res["optimum_100_laps"]["mass_kg"] / res["baseline"]["mass_kg"])
    # same-life redesign: keep the baseline's predicted life but minimise mass
    base_life = 10 ** min(life_bounds(BASE)[k][0][0] for k in CON[:3])
    same = solve(base_life)
    res["optimum_same_life_as_baseline"] = describe(same)
    print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if "sigma" not in kk})
                      for k, v in res.items()}, indent=1))
    (OUT / "optimum.json").write_text(json.dumps(res, indent=1))

    rows = []
    for L in [25, 40, 60, 95, 150, 250, 400, 650, 1000, 2000]:
        t = solve(L, seeds=(1, 2, 3))
        if t is None:
            continue
        r = describe(t)
        rows.append({"req_life_repeats": L, "req_life_laps": 4 * L, "mass_kg": r["mass_kg"],
                     "pred_min_life_laps": r["pred_min_life_laps"], **r["thickness_mm"]})
        print(f"L_req {4 * L:6d} laps -> {r['mass_kg']:.3f} kg  t = {list(t)}")
    pd.DataFrame(rows).to_csv(OUT / "pareto.csv", index=False)

    # FE verification list: optimum, same-life redesign, and three Pareto points (unique thickness sets)
    cand = [opt, same] + [np.array([r[v] for v in S.VARS]) for r in rows if r["req_life_repeats"] in (150, 650, 2000)]
    seen, ver = set(), []
    for t in cand:
        key = tuple(np.round(t, 1))
        if key in seen:
            continue
        seen.add(key)
        ver.append({"run": 201 + len(ver), **dict(zip(S.VARS, key))})
    pd.DataFrame(ver).to_csv(OUT / "verify_matrix.csv", index=False)
    print(pd.DataFrame(ver).to_string(index=False))


if __name__ == "__main__":
    main()
