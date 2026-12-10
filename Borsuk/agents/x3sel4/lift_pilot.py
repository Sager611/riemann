"""Numerical placement test for the angular C-A-risky eight-ray core."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from math import radians
from sys import stdout

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

type Vec = NDArray[np.float64]
ROWS = (0, 120, 240, 53, 173, 293, -60, 72)
EDGES = ((0, 6), (0, 7), (1, 3), (1, 5), (1, 6), (2, 6), (2, 7), (4, 7))
OWN = np.array((0, 0, 0, 1, 1, 1, 2, 2))
SIZE = len(ROWS)
FEAS_TOL = -1e-8
TH = np.array(tuple(map(radians, ROWS)))
B_DIR = np.stack((np.cos(TH), np.sin(TH)), axis=1)
LEFT, RIGHT = np.triu_indices(SIZE + 3, 1)
EI, EJ = np.array(EDGES, dtype=np.int64).T + 3


def _constraints(z: Vec) -> Vec:
    r = z[0]
    t = np.array((0.0, z[1], z[2]))
    dirs = np.stack((np.cos(t), np.sin(t)), axis=1)
    w = z[3 : 3 + 2 * SIZE].reshape((SIZE, 2))
    p = np.concatenate((w, z[3 + 2 * SIZE : -1, None] * B_DIR), axis=1)
    contacts = np.concatenate((np.sqrt(r) * dirs, np.zeros((3, 2))), axis=1)
    x = np.concatenate((contacts, p), axis=0)
    d = np.sum((x[LEFT] - x[RIGHT]) ** 2, axis=1)
    owner = w @ dirs.T
    return np.concatenate(
        (
            r - np.sum(p * p, axis=1),
            1 - d,
            np.sum((x[EI] - x[EJ]) ** 2, axis=1) - z[-1],
            (owner[np.arange(SIZE), OWN, None] - owner).ravel(),
        ),
    )


def _run() -> None:
    rng = np.random.default_rng(369)
    best = 0.0
    for k in range(8):
        r = 0.30425 + 0.015 * rng.random()
        angles = np.radians(np.array((0.0, 126.0, 252.0)) + rng.normal(0.0, 3.0, 3))
        init = np.column_stack((np.cos(angles), np.sin(angles)))[OWN]
        w = 0.31 * init + rng.normal(0.0, 0.10, (SIZE, 2))
        z = np.concatenate(
            (
                np.array((r, angles[1], angles[2])),
                w.ravel(),
                np.full(SIZE, 0.28),
                np.array((0.9,)),
            ),
        )
        bounds = (
            [
                (1521 / 5000, 0.329),
                (radians(114), radians(132)),
                (radians(246), radians(270)),
            ]
            + [(-0.575, 0.575)] * (SIZE * 2)
            + [(0.25, 0.575)] * SIZE
            + [(0, 1)]
        )
        result = minimize(
            lambda x: -x[-1],
            z,
            method="SLSQP",
            bounds=bounds,
            constraints=({"type": "ineq", "fun": _constraints},),
            options={"maxiter": 280, "ftol": 1e-11},
        )
        error = float(np.min(_constraints(result.x)))
        if error >= FEAS_TOL:
            best = max(best, result.x[-1])
        stdout.write(f"{k}: far²={result.x[-1]:.8f}, min slack={error:.2g}\n")
    stdout.write(f"Best numerically feasible far²: {best:.9f}\n")


if __name__ == "__main__":
    _run()
