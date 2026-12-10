"""Propose longitudinal/defect boxes for the scalar triangle relaxation."""

from argparse import ArgumentParser

import numpy as np
from probe import Array
from scipy.optimize import Bounds, minimize

A = np.sqrt(3) * 0.201
S = np.sqrt(49 / 50)
K = np.sqrt(0.0308)
L = 0.251097


def margins(v: Array, *, tied: bool) -> Array:
    q, r, d, w = v.reshape(4, 3)
    total = q * q + r * r + d + w * w
    out = np.r_[
        3 / 8 - total,
        L + d + 2 * A * q + K * w - S * r,
        q[:2] + r[:2] / np.sqrt(2),
        -q[2] - r[2] / (2 * np.sqrt(2)),
        1 / 8 - d.sum(),
    ]
    return (
        np.r_[out, q[2] * q[2] + r[2] * r[2] - 0.25 + 2 * d[2] + 2 * d[2] * d[2]]
        if tied
        else out
    )


def budget(v: Array, *, tied: bool) -> float:
    q, r, d, _ = v.reshape(4, 3)
    t = float(d.sum())
    planar = np.sqrt(r[0] * r[0] + r[1] * r[1] - r[0] * r[1])
    e = (q * q + r * r).sum() - q.sum() ** 2 - max(0, planar - r[2]) ** 2
    floor = (
        (1 / 2 + 2 * t / 3 - 4 * t * t / 3)
        if tied
        else (2 / 3 + 4 * t / 3 - 4 * t * t / 9)
    )
    return float(floor - e)


def solve(starts: int, *, tied: bool) -> None:
    rng = np.random.default_rng(431310)
    best = 100.0
    for _ in range(starts):
        x0 = np.r_[
            rng.uniform(0.1, 0.4, 2),
            -0.33,
            rng.uniform(0.2, 0.52, 2),
            0.12,
            [0.02] * 3,
            [0.2] * 3,
        ]
        fit = minimize(
            lambda p: budget(p, tied=tied),
            x0,
            method="SLSQP",
            bounds=Bounds(
                [-0.62] * 3 + [0] * 9,
                [0.62, 0.62, 0] + [0.62] * 3 + [0.113] * 3 + [0.62] * 3,
            ),
            constraints=({"type": "ineq", "fun": lambda p: margins(p, tied=tied)},),
            options={"maxiter": 95, "ftol": 1e-10},
        )
        if np.min(margins(fit.x, tied=tied)) >= -1e-7 and float(fit.fun) < best:
            best = float(fit.fun)
            print("aggregate gap", best, fit.x.reshape(4, 3), flush=True)


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--tied", action="store_true")
    p.add_argument("--starts", type=int, default=8)
    args = p.parse_args()
    solve(args.starts, tied=args.tied)
