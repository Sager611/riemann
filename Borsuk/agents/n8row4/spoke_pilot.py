"""Numerical only: two opposite poles against a symmetric direction-restricted lock."""

from math import sqrt
from sys import argv

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize  # type: ignore[import-untyped]

Vec = NDArray[np.float64]
R = sqrt(3 / 8)
EQUATOR = "--equator" in argv
RADIAL = "--radial" in argv
JOIN = RADIAL or EQUATOR or "--join" in argv
H = 0.61236 if JOIN else 1 / sqrt(3)
K = 0.578 if JOIN else 0.882  # bound on the polar pole dot with low directions
M = 1e-5
C = 0.20001
CONTACTS = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))) / sqrt(8)


def squared(v: Vec) -> float:
    return float(v @ v)


def value(s: Vec) -> float:
    return squared(s[2:5] - s[5:8]) + 2 * (1 - C) * float(s[1]) ** 2


def slack(s: Vec) -> Vec:
    h, g = map(float, s[:2])
    x = M + sqrt(3 / 4 - H * H - (h if EQUATOR else 2 * h * H))
    y = sqrt(1 / 8 - h * h / 2)
    allowed = [g - h - 1e-5, 1 / sqrt(8) - x, x - y]
    a, b = np.array((x, y, y)), np.array((x, -y, -y))
    p, q = s[2:5], s[5:8]
    t = float(s[8]) if RADIAL else h
    z = sqrt(1 / 8 - t * t / 2)
    if RADIAL:
        allowed.extend((h - t, x - z - 1e-4))
    pole_dot = 0.0 if EQUATOR else K
    lat_dot = 0.980 if EQUATOR else 0.918 if RADIAL else 1.0
    for is_pole, w in ((True, p), (False, q)):
        k = pole_dot if is_pole else lat_dot
        allowed.append(3 / 8 - g * g - squared(w))
        allowed.extend(1 - g * g - squared(w - c) for c in CONTACTS)
        low_cap = 1 - h * h - g * g - 2 * k * h * g
        allowed.extend(low_cap - squared(w - v) for v in (a, b))
        if RADIAL:
            ka = k if is_pole else 1.0
            allowed.extend(1 - t * t - g * g - 2 * ka * t * g - squared(w - v)
                           for v in ((x, z, z), (x, -z, -z)))
            # Ensures the worst on all radial segments occurs at the top height.
            allowed.append(2 * k * g - abs(float(w[1] + w[2])) * h / y)
        khi = (0.578 if is_pole else 0.918) if EQUATOR else 1.0
        allowed.append(1 - g*g - H*H - 2*khi*g*H - squared(w - np.array((M, 0, 0))))
    for w in (p, q):
        for v in (p, q):
            allowed.append(1 - 4 * g * g - squared(w - v[[0, 2, 1]]))
    return np.array(allowed, dtype=np.float64)


def main() -> None:
    rng = np.random.default_rng(24)
    floor = 0.249 if EQUATOR else 0.204 if JOIN else 0.249
    h_start = 0.254 if EQUATOR else 0.215 if RADIAL else 0.205 if JOIN else 0.254
    bounds = [(floor, 0.264), (floor, 0.265)] + [(-R, R)] * 6
    if RADIAL:
        bounds.append((0.001, 0.264))
    count, best = 0, -1.0
    for i in range(24):
        start = np.array((h_start, h_start + 0.001, 0.0, 0.42, -0.02, 0.0, -0.42, 0.02))
        start[2:] += rng.uniform(-0.12, 0.12, 6)
        if RADIAL:
            start = np.r_[start, 0.17]
        result = minimize(
            lambda s: -value(s), start, method="SLSQP", bounds=bounds,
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
