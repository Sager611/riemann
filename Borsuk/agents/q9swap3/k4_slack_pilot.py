"""Eight-scalar anchor-slack relaxation for a paired K4; numerical only."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

import numpy as np
from chain_check import GAP, B, C
from port_candidates import Vector
from scipy.optimize import minimize

B0, C0 = float(B), float(C)
K = 3 / 16 + C0**2 / 2 - C0 / 4


def inequalities(x: Vector) -> Vector:
    """Necessary mass, gate, sign and same-label constraints at the four ends."""
    a, h, gap = x[:4], x[4:8], x[8]
    m = 1 + 8 * a
    peak = (1 - 2 * h**2 + 8 * a**2) / m
    opp = 0.5 - K + (1 + 2 * C0) * a - 2 * B0 * h
    cs = [gap + 8 * a[i] * a[j] - 2 * h[i] * h[j] for i, j in ((0, 1), (2, 3))]
    ds = [gap + 8 * a[i] * a[j] + 2 * h[i] * h[j] - peak[i] * peak[j] for i, j in ((0, 2), (1, 3))]
    es = [gap + 8 * a[i] * a[j] + 2 * h[i] * h[j] for i, j in ((0, 3), (1, 2))]
    return np.hstack((7 / 16 - h**2 - a, opp, 0.25 + 1.5 * gap - sum(a), cs, ds, es))


def main() -> None:
    """Minimise slack over this relaxation; positive slack is only a pilot."""
    rng = np.random.default_rng(31)
    best = 1.0
    for _ in range(18):
        seed = np.hstack((rng.uniform(-0.04, 0.14, 4), rng.uniform(0, 0.5, 4), 0.1))
        res = minimize(lambda x: float(x[-1]), seed, method="SLSQP", bounds=[(-0.124, 0.4375)] * 4 + [(0, 1 - B0)] * 4 + [(0, 0.3)],
                       constraints=({"type": "ineq", "fun": inequalities},), options={"ftol": 2e-11, "maxiter": 100})
        if np.min(inequalities(res.x)) >= -1e-8 and res.x[-1] < best:
            best = float(res.x[-1])
            print(f"gap={best:.8f} vs {float(1 - GAP):.8f}; a={res.x[:4]}; h={res.x[4:8]}")


if __name__ == "__main__":
    main()
