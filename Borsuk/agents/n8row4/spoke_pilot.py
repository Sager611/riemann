"""Numerical only: two opposite poles against a symmetric direction-restricted lock."""

from math import sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
R = sqrt(3 / 8)
H = 1 / sqrt(3)
K = 0.882  # support in ±high directions plus a meridian orthogonal to tilt
M = 1e-5
C = 0.20001
CONTACTS = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))) / sqrt(8)


def squared(v: Vec) -> float:
    return float(v @ v)


def value(s: Vec) -> float:
    return squared(s[2:5] - s[5:8]) + 2 * (1 - C) * float(s[1]) ** 2


def slack(s: Vec) -> Vec:
    h, g = map(float, s[:2])
    x = M + sqrt(3 / 4 - H * H - 2 * h * H)
    y = sqrt(1 / 8 - h * h / 2)
    allowed = [g - h - 1e-5, 1 / sqrt(8) - x, x - y]
    a, b = np.array((x, y, y)), np.array((x, -y, -y))
    p, q = s[2:5], s[5:8]
    for w, k in ((p, K), (q, 1.0)):
        allowed.append(3 / 8 - g * g - squared(w))
        allowed.extend(1 - g * g - squared(w - c) for c in CONTACTS)
        allowed.extend(1 - h * h - g * g - 2 * k * h * g - squared(w - v) for v in (a, b))
        allowed.append(1 - (g + H) ** 2 - squared(w - np.array((M, 0, 0))))
    for w in (p, q):
        for v in (p, q):
            allowed.append(1 - 4 * g * g - squared(w - v[[0, 2, 1]]))
    return np.array(allowed, dtype=np.float64)


def main() -> None:
    rng = np.random.default_rng(24)
    bounds = [(0.249, 0.264), (0.249, 0.265)] + [(-R, R)] * 6
    count, best = 0, -1.0
    for i in range(24):
        start = np.array((0.254, 0.255, 0.0, 0.42, -0.02, 0.0, -0.42, 0.02))
        start[2:] += rng.uniform(-0.12, 0.12, 6)
        result = minimize(
            lambda s: -value(s), start, method="SLSQP", bounds=bounds,
            constraints=({"type": "ineq", "fun": slack},),
            options={"maxiter": 250, "ftol": 1e-11},
        )
        if float(np.min(slack(result.x))) < -1e-8:
            continue
        count += 1
        val = value(result.x)
        if val > best:
            best = val
            print(i + 1, f"{best:.10f}", np.round(result.x, 8).tolist())
        if best >= 1 - 1e-8:
            break
    print(f"Feasible candidates: {count}; best squared distance: {best:.10f}")


if __name__ == "__main__":
    main()
