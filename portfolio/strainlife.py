"""Local strain-life fatigue of a strain history: rainflow (ASTM E1049 three-point), Neuber + Masing, Morrow, Miner."""
import numpy as np
from scipy.optimize import brentq

E, KP, NP = 203000.0, 1485.0, 0.15          # MPa, cyclic K', n'
SF, B, EF, C = 1350.0, -0.087, 0.48428, -0.58
CAEL = 2e7                                  # endurance, reversals


def turning_points(x):
    d = np.diff(x)
    keep = np.r_[True, d[1:] * d[:-1] < 0, True]
    return x[keep], np.flatnonzero(keep)


def rainflow(x):
    """Returns arrays: range, mean, count (0.5 or 1), index of the cycle's closing point."""
    tp, idx = turning_points(x)
    st, si, out = [], [], []
    for v, i in zip(tp, idx):
        st.append(v); si.append(i)
        while len(st) >= 3:
            X, Y = abs(st[-1] - st[-2]), abs(st[-2] - st[-3])
            if X < Y:
                break
            if len(st) == 3:
                out.append((Y, 0.5 * (st[-2] + st[-3]), 0.5, si[-2])); st.pop(0); si.pop(0)
            else:
                out.append((Y, 0.5 * (st[-2] + st[-3]), 1.0, si[-2])); del st[-3:-1]; del si[-3:-1]
    for k in range(len(st) - 1):
        out.append((abs(st[k + 1] - st[k]), 0.5 * (st[k + 1] + st[k]), 0.5, si[k + 1]))
    a = np.array(out)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3].astype(int)


def neuber_range(de_pseudo):
    """Local (strain range, stress range) from a pseudo-elastic strain range, Masing doubled cyclic curve."""
    dse = E * de_pseudo
    f = lambda ds: ds * (ds / E + 2 * (ds / (2 * KP)) ** (1 / NP)) - dse ** 2 / E
    ds = brentq(f, 1e-9, dse + 1e-9)
    return ds / E + 2 * (ds / (2 * KP)) ** (1 / NP), ds


def morrow_life(ea, sm):
    """Reversals 2N from strain amplitude and mean stress (Morrow elastic-term correction)."""
    g = lambda l2n: (SF - sm) / E * (10 ** l2n) ** B + EF * (10 ** l2n) ** C - ea
    if g(np.log10(CAEL)) >= 0:          # demand below the endurance amplitude: non-damaging
        return np.inf
    return 10 ** brentq(g, -1, np.log10(CAEL))


def analyse(eps):
    rng, mean, cnt, idx = rainflow(eps)
    keep = rng > 1e-6
    rng, mean, cnt, idx = rng[keep], mean[keep], cnt[keep], idx[keep]
    ea_loc = np.empty(len(rng)); dmg = np.empty(len(rng))
    for k, (r, m) in enumerate(zip(rng, mean)):
        de, ds = neuber_range(r)
        ea_loc[k] = de / 2
        sm = np.clip(E * m, -0.9 * SF, 0.9 * SF)       # mean stress from the (elastic) mean strain
        n2 = morrow_life(de / 2, sm)
        dmg[k] = cnt[k] / (n2 / 2) if np.isfinite(n2) else 0.0
    return dict(range=rng, mean=mean, count=cnt, idx=idx, ea=ea_loc, damage=dmg)
