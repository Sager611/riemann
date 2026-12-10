"""Numerical feasibility pilot for actual top pins on the nine-site core."""

from itertools import product
from math import cos, pi, sin, sqrt
from sys import argv

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
R = sqrt(3) / 2
Q = 5 / (4 * sqrt(3))
B = sqrt(7 / 48)
D = 1 / (2 * sqrt(3))
I = np.eye(5)
N, M, E, F, T = I
A = np.array([N, -N / 2 + R * M, -N / 2 - R * M])
CORE = np.array([R * E, -R * E, T / 2 + R * F, T / 2 - R * F, T, *(
    s * Q * E - T / 2 + j * (-D * F + B * N) for j, s in product((1, -1), repeat=2)
)])


def frame(a: float, theta: float) -> tuple[Vec, Vec]:
    """Return the axis and rays; theta is measured from g to e."""
    b = sqrt(1 - a * a)
    c = -a * T + b * F
    g = b * T + a * F
    return c, np.array([cos(theta + k * 2 * pi / 3) * g + sin(theta + k * 2 * pi / 3) * E for k in range(3)])


def pin(target: int, owner: int, c: Vec, rays: Vec, extras: Vec) -> tuple[float, Vec]:
    """Find a unit pin at exact distance sqrt(3) from its target, with top slack."""
    data = np.concatenate((A, CORE, extras))
    bounds = ((data * data).sum(axis=1) - 2) / 2
    p = CORE[target]
    k = ((p @ p) - 2) / 2
    scores = A[owner] + c - rays
    own = A[owner] - A
    geom = np.array([row for i, row in enumerate(data) if i != 3 + target])
    geom_bounds = np.array([v for i, v in enumerate(bounds) if i != 3 + target])

    def eq(v: Vec) -> Vec:
        x = v[:5]
        return np.array([x @ x - 1, x @ p - k])

    def ineq(v: Vec) -> Vec:
        x = v[:5]
        return np.concatenate((geom @ x - geom_bounds, own @ x, scores @ x - v[5]))

    seeds = (A[owner], A[owner] + c, A[owner] - p, c - p)
    best: tuple[float, Vec] = (-10.0, np.zeros(5))
    for seed in seeds:
        orth = seed - (seed @ p) / (p @ p) * p
        start = (k / (p @ p)) * p + sqrt(1 - k * k / (p @ p)) * orth / np.linalg.norm(orth)
        ans = minimize(lambda v: -float(v[5]), np.r_[start, -1.0], constraints=[
            {"type": "eq", "fun": eq}, {"type": "ineq", "fun": ineq},
        ], method="SLSQP", options={"ftol": 1e-10, "maxiter": 150})
        if np.max(np.abs(eq(ans.x))) < 1e-7 and np.min(ineq(ans.x)) > -1e-7 and ans.x[5] > best[0]:
            best = (float(ans.x[5]), ans.x[:5])
        if best[0] > .46:
            break
    return best


def main() -> None:
    """Print per-role score bounds found in the one selected frame."""
    a = float(argv[1]) if len(argv) > 1 else 12 / 37
    theta = float(argv[2]) * pi / 180 if len(argv) > 2 else 0.0
    c, rays = frame(a, theta)
    selected = np.zeros((0, 5))
    for target in range(len(CORE)):
        p = CORE[target]
        scores = [pin(target, owner, c, rays, selected)[0] for owner in range(3)]
        print(target, round(float(c @ p), 5), ' '.join(f'{v:.6f}' for v in scores))


if __name__ == '__main__':
    main()
