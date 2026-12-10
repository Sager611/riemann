"""Bounded feasibility pilot for a reflected four-clique with two low mono edges."""

import numpy as np
from chain_check import J, sites
from pilot import distances
from port_candidates import Vector
from scipy.optimize import minimize

OLD = np.array([[float((x.lo + x.hi) / 2) for x in p] for p in sites()])
FLIP = np.array([1] * 8 + [-1])
PERM = [*J, 8]
LABELS = (0, 3)


def eq(v: Vector) -> Vector:
    """Barycentric masses and four unit equations up to reflection."""
    x, y = v[:9], v[9:18]
    jx, jy = x[PERM] * FLIP, y[PERM] * FLIP
    z = np.array([x - y, x - jy, x - jx, y - jy])
    return np.hstack((x[:8].sum() - 1, y[:8].sum() - 1, distances(z) - 1))


def ineq(v: Vector) -> Vector:
    """Compatibility with the mandatory sites, strict label gaps and heights."""
    res = []
    for i, k in enumerate(LABELS):
        y = v[9 * i : 9 * (i + 1)]
        res.extend(1 - v[-1] - distances(y - OLD))
        res.extend(y[k] - y[j] - 0.001 for j in range(8) if j != k)
        res.append(y[8] - 0.05)
    return np.array(res)


def main() -> None:
    """Emit seeds only when all equality residuals and inequalities pass."""
    rng = np.random.default_rng(1)
    seeds = 0.08 * rng.standard_normal((12, 2, 9))
    for a in seeds:
        for row, k in zip(a, LABELS, strict=True):
            row[:8] += 0.055
            row[k] += 0.56
            row[8] = 0.33
        res = minimize(lambda v: -v[-1], np.append(a.ravel(), 0.001),
                       constraints=({"type": "eq", "fun": eq}, {"type": "ineq", "fun": ineq}),
                       method="SLSQP", options={"maxiter": 100, "ftol": 1e-11})
        slack = float(res.x[-1])
        err = max(float(np.max(np.abs(eq(res.x)))), -float(np.min(ineq(res.x))))
        print(f"slack={slack:.9f}, err={err:.3g}")
        if slack > 0.00001 and err < 1e-8:
            print(tuple(round(float(x) * 10**9) for x in res.x[:18]))
            return


if __name__ == "__main__":
    main()
