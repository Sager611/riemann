"""Numerical discriminator only: can one pole chord fit the locked axial lens?"""

from math import cos, pi, sin, sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize  # type: ignore[import-untyped]

Vec = NDArray[np.float64]
R = sqrt(3 / 8)
P = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))) / sqrt(8)


def squared(v: Vec) -> float:
    return float(v @ v)


def value(s: Vec) -> float:
    p, q = s[2:4]
    return squared(s[4:7] - s[7:10]) + float(p * p + q * q - 0.4 * p * q)


def slack(s: Vec) -> Vec:
    h, theta, p, q = map(float, s[:4])
    x = sqrt(3 / 8 - 2 * h * R)
    k = sqrt(1 / 4 - h * h)
    y, z = k * cos(theta), k * sin(theta)
    sites = np.vstack((P, (x, y, z), (x, -y, -z)))
    allowed = [p - h, q - h, x - y, x - z]
    for g, w in ((p, s[4:7]), (q, s[7:10])):
        allowed.append(3 / 8 - g * g - squared(w))
        allowed.extend(1 - g * g - squared(w - a) for a in sites[:4])
        allowed.extend(1 - (g + h) ** 2 - squared(w - a) for a in sites[4:])
    return np.array(allowed, dtype=np.float64)


def main() -> None:
    rng = np.random.default_rng(7)
    bounds = [(1 / (8 * R), 2 * R - 1), (0, pi / 2), (0.2, R), (0.2, R)]
    bounds += [(-R, R)] * 6
    best = -1.0
    count = 0
    for i in range(48):
        x0 = np.r_[0.21, pi / 4, 0.22, 0.22, rng.uniform(-0.2, 0.2, 6)]
        result = minimize(
            lambda s: -value(s), x0, method="SLSQP", bounds=bounds,
            constraints=({"type": "ineq", "fun": slack},),
            options={"maxiter": 250, "ftol": 1e-11},
        )
        candidate: Vec = result.x
        if float(np.min(slack(candidate))) < -1e-8:
            continue
        count += 1
        val = value(candidate)
        if val > best:
            best = val
            print(i + 1, f"{best:.10f}", np.round(candidate, 8).tolist())
        if best >= 1 - 1e-8:
            break
    print(f"Feasible candidates: {count}; best squared distance: {best:.10f}")


if __name__ == "__main__":
    main()
