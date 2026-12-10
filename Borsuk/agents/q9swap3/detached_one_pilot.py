"""Minimal neighbourhoods blocking the detached protected-list rows."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import product
from sys import argv

import numpy as np
from chain_check import B, fixture
from irreducible_eight import EDGES, HUES, points
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize

Vec = NDArray[np.float64]


def masks() -> tuple[int, ...]:
    """A blocked mask has no reserve row avoiding all requested hits."""
    lists = [(c, 8) for c in HUES]
    lists[3] = (*lists[3], 2)
    lists[7] = (*lists[7], 3)
    rows = {sum(1 << i for i, c in enumerate(r) if c == 8) for r in product(*lists) if all(r[i] != r[j] for i,j in EDGES)}
    failures = []
    for b in sorted(range(256), key=int.bit_count):
        if all(b & r for r in rows) and not any((p & b) == p for p in failures):
            failures.append(b)
    print(f"Reserve patterns {len(rows)}, minimal blocked masks {len(failures)}")
    return tuple(failures)


def screen(bs: tuple[int, ...]) -> None:
    """LP over independent Q; positive margin can become a rational dual proof."""
    raw = fixture(mutate=False)[0]
    p = np.array([[float((q.lo+q.hi)/2) for q in z] for z in (*raw, *points(raw))])
    metric = np.array([0.5]*8 + [1.0])
    m = np.c_[-2*p*metric, np.ones(len(p))]
    n = p**2 @ metric
    for b in bs:
        ids = tuple(i for i in range(8) if (b >> i) & 1)
        ix = [60+i for i in ids]
        a = np.vstack((np.c_[m, np.zeros(len(p))], np.c_[-m[ix], np.ones(len(ix))]))
        rhs = np.hstack((1-n, n[ix]))
        result = linprog(np.array([0.0]*10 + [-1.0]), A_ub=a, b_ub=rhs,
                         A_eq=np.array([[1.0]*8 + [0.0]*3]), b_eq=[1.0],
                         bounds=[(-0.5,1)]*8 + [(-float(1-B),float(1-B)),(0.0625,0.625),(0,1)],
                         method="highs", options={"threads":1,"parallel":False})
        cap = float(result.x[-1])
        print(ids, f"{cap:.8f}")
        if cap < 0.9999:
            continue
        keep = np.delete(p, ix, axis=0)
        for j in sorted({HUES[k] for k in ids}):
            other = [i for i in range(8) if i != j]

            def eq(x: Vec) -> Vec:
                return np.hstack((sum(x[:8])-1, (x[:9]-p[ix])**2 @ metric - 1))

            def con(x: Vec) -> Vec:
                return np.hstack((1-x[-1]-(x[:9]-keep)**2 @ metric, x[j]-x[other]-1e-5))

            fit = minimize(lambda x: -float(x[-1]), np.append(result.x[:9],0.0), method="SLSQP",
                           constraints=({"type":"eq","fun":eq},{"type":"ineq","fun":con}),
                           options={"maxiter":130,"ftol":1e-11})
            err = max(float(max(abs(eq(fit.x)))), -float(min(con(fit.x))))
            print(f"  active {j}: slack {fit.x[-1]:.9f}, error {err:.3g}", tuple(round(float(v)*10**10) for v in fit.x[:9]))


if __name__ == "__main__":
    ms = masks()
    if argv[1:] == ["--screen"]:
        screen(ms)
    else:
        print(tuple(tuple(i for i in range(8) if b & 1 << i) for b in ms))
