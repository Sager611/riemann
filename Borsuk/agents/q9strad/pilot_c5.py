"""Numerical proposal only: diameter C5 in one strict projection cell."""

from itertools import combinations
from math import acos, cos, pi, sin

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
PAIRS = tuple(combinations(range(5), 2))
EDGE = tuple(i for i, (a, b) in enumerate(PAIRS) if (b - a) % 5 in (1, 4))


def ceq(z: Vec) -> Vec:
    return z[:-1].reshape(5, 9)[:, :8].sum(axis=1) - 1


def cineq(z: Vec) -> Vec:
    p = z[:-1].reshape(5, 9)
    mu, h = p[:, :8], p[:, 8]
    w = 1 + 2 * mu - (np.sum(mu * mu, axis=1) + 2 * h * h)[:, None]
    d = np.array([np.sum((mu[a] - mu[b]) ** 2) / 2 + (h[a] - h[b]) ** 2 for a, b in PAIRS])
    return np.r_[w.ravel(), (mu[:, 0, None] - mu[:, 1:] - 1 / 16).ravel(), 1 - d, d[list(EDGE)] - z[-1]]


def objective(z: Vec) -> float:
    return -float(z[-1])


def main() -> None:
    radius = 1 / (2 * sin(2 * pi / 5))
    v = np.array([0, 4, 4, 4, -3, -3, -3, -3], dtype=float)
    v /= np.linalg.norm(v) / 2**0.5
    baseline = np.r_[0.43, np.full(7, 0.57 / 7)]
    for k, tilt in enumerate((0.0, pi / 20, pi / 10, acos(1 / 8), 0.23, 0.68)):
        phi = [4 * pi * j / 5 + tilt for j in range(5)]
        p = np.array([np.r_[baseline + v * (radius * cos(t)), radius * sin(t)] for t in phi])
        z = np.r_[p.ravel(), 0.9]
        result = minimize(objective, z, constraints=({'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cineq}),
                          method='SLSQP', options={'ftol': 1e-12, 'maxiter': 300})
        print(k, float(result.x[-1]), float(np.min(cineq(result.x))), flush=True)
        if result.x[-1] >= 1 - 1e-8 and np.min(cineq(result.x)) >= -1e-8:
            print(np.array2string(result.x[:-1].reshape(5, 9), precision=9))
            break


if __name__ == '__main__':
    main()
