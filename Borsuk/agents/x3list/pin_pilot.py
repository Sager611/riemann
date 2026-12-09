"""Numerical feasibility pilot: one 120° sector, two full-list pins."""

# ruff: noqa: INP001
from itertools import combinations
from math import pi, sqrt
from sys import stdout

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

type Vector = NDArray[np.float64]
R = sqrt(1 / 3)
THRESHOLD = 0.998001
TURN = 2 * pi / 3
NEAR = 1e-9
ACCEPT = 1e-7
CONTACTS = 3
HIGH = (
    (3, 6),
    (3, 7),
    (3, 8),
    (6, 4),
    (6, 5),
    (4, 9),
    (4, 10),
    (5, 11),
    (5, 12),
    (7, 13),
    (7, 14),
    (8, 15),
    (8, 16),
)
PAIRS = tuple((i, j) for i, j in combinations(range(17), 2) if j >= CONTACTS)


def _points(v: Vector) -> Vector:
    a, h, theta, s0, s2, v0, v2, gap, inset, e0, e2 = map(float, v[:11])
    b = sqrt(R * R - a * a) - NEAR
    k = sqrt(R * R - h * h) - NEAR
    alpha = TURN - gap
    depth = 0.25 - NEAR
    rows = [(R, TURN * i, 0, 0) for i in range(3)]
    for flip in (False, True):
        base = alpha if flip else 0.0
        small = -inset if flip else inset
        rows.extend(
            (
                (a, 0, b, base),
                (h, TURN + theta, k, base + small),
                (h, -TURN - theta, k, base + small),
            ),
        )
    for flip in (False, True):
        base = pi + (alpha - inset if flip else inset)
        u, w = (-v0, -v2) if flip else (v0, v2)
        rows.extend(
            (
                (e0, -s0, depth, base + u),
                (e2, -TURN + s2, depth, base + w),
                (e0, s0, depth, base + u),
                (e2, TURN - s2, depth, base + w),
            ),
        )
    change = np.array(rows, dtype=np.float64)
    radius = change[:, (0, 0, 2, 2)]
    theta2 = change[:, (1, 1, 3, 3)]
    return radius * np.where(np.arange(4) % 2 == 0, np.cos(theta2), np.sin(theta2))


def _margins(z: Vector) -> Vector:
    x = _points(z)
    dif = x[:, None, :] - x[None, :, :]
    ds = np.sum(dif * dif, axis=-1)
    slack = float(z[-1])
    return np.array(
        [1 - ds[i, j] - slack for i, j in PAIRS]
        + [ds[i, j] - THRESHOLD - slack for i, j in HIGH],
        dtype=np.float64,
    )


def _main() -> None:
    bound = (
        (0.001, 0.028),
        (0.074, 0.105),
        (-0.08, 0.08),
        (-0.064, 0.064),
        (-0.064, 0.064),
        (0, 0.22),
        (0, 0.22),
        (0.00002, 0.015),
        (0, 0.012),
        (0.497, sqrt(1 / 3 - 1 / 16) - NEAR),
        (0.497, sqrt(1 / 3 - 1 / 16) - NEAR),
        (-0.08, 0.0009995),
    )
    low, high = np.asarray(bound).T
    rng = np.random.default_rng(0)
    best = -0.08
    for turn in range(10):
        starter = np.array(
            (
                0.025,
                0.087,
                0,
                0.025,
                0.025,
                0.06,
                0.06,
                0.0001,
                0,
                high[9],
                high[10],
                -0.01,
            ),
            dtype=np.float64,
        )
        if turn:
            starter = np.clip(
                starter + rng.normal(size=12) * (high - low) * 0.1, low, high,
            )
        result = minimize(
            lambda z: -float(z[-1]),
            starter,
            method="SLSQP",
            bounds=bound,
            constraints=({"type": "ineq", "fun": _margins},),
            options={"maxiter": 300, "ftol": 1e-10},
        )
        z = np.asarray(result.x)
        residual = float(min(_margins(z)) + z[-1])
        best = max(best, residual)
        stdout.write(
            f"{turn}: min raw slack {residual:.10g}, iterations {result.nit}\n",
        )
        if residual > ACCEPT:
            raw = _points(z)
            raw[:, (1, 3)] *= 2 / (R * sqrt(3))
            raw[:, (0, 2)] = raw[:, (0, 2)] / R + raw[:, (1, 3)] / 2
            for row in np.rint(raw * 10**8).astype(np.int64):
                stdout.write(f"{tuple(map(int, row))}\n")
            break
    stdout.write(f"best pilot: {best:.10g}\n")


if __name__ == "__main__":
    _main()
