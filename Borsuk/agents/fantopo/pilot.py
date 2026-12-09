"""Numerical falsifier for a translated simplex cone; not a certificate."""

import sys

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]

R = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3043
H = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0112


def ball(p: Vec) -> float:
    return float(R - p @ p - H * H + (p.sum() + H) ** 2 / 5)


def distance(v: Vec) -> float:
    q = v[:4] - v[4:]
    return float(q @ q - q.sum() ** 2 / 5)


def inequalities(v: Vec, k: int) -> Vec:
    x, y = v[:4], v[4:]
    q = x - y
    vals = [ball(x), ball(y), *q[:k], *-q[k:]]
    if k == 2:
        vals.append(np.sqrt(0.3) - 0.6 * x.sum() + x[2:].sum() + 0.4 * H)
    return np.array(vals)


def main() -> None:
    rng = np.random.default_rng(11)
    for k in range(3):
        best = 0.0
        witness = np.zeros(8)
        for _ in range(12):
            result = minimize(
                lambda v: -distance(v), rng.random(8) * 0.45, method="SLSQP",
                bounds=[(0.0, 1.0)] * 8, options={"ftol": 1e-12, "maxiter": 200},
                constraints=[{"type": "ineq", "fun": inequalities, "args": (k,)}],
            )
            if min(inequalities(result.x, k)) >= -1e-9 and -result.fun > best:
                best, witness = float(-result.fun), result.x
        print(f"k={k} max sample {best:.10f} at {witness.round(8)}")


if __name__ == "__main__":
    main()
