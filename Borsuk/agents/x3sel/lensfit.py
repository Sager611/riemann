"""Bounded numerical ordinary/tied-bearing K2,3 screens, not exclusions."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations
from math import pi
from sys import stdout

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

type F = NDArray[np.float64]
STARTS = 12
FEAS_TOL, CANDIDATE = -1e-8, 0.99801
D0 = 2 * pi / 3


def _circle(a: F) -> F:
    return np.stack((np.cos(a), np.sin(a)), axis=-1)


def _obj(v: F) -> float:
    return -float(v[-1])


def _run(*, split: bool, stars: bool) -> None:
    m = 3 if split else 2
    owner_ids = (0, 0, 1, 1, 1, 2, 2, 2) if stars else (0,) * m + (1,) * 3
    n = len(owner_ids)
    ij = tuple(
        np.array(v, dtype=int) for v in zip(*combinations(range(n + 3), 2), strict=True)
    )
    own = np.array(owner_ids)
    oth = np.array(tuple(tuple(j for j in range(3) if j != k) for k in owner_ids))
    if stars:
        joins = ((0, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7))
    elif split:
        joins = ((0, m), (0, m + 1), (0, m + 2), (1, m), (2, m + 1), (2, m + 2))
    else:
        joins = ((0, m), (0, m + 1), (0, m + 2), (1, m), (1, m + 1), (1, m + 2))
    ex, ey = zip(*joins, strict=True)

    def con(v: F) -> F:
        a, sep, r, g, h, bound = v[-6:]
        bearings = (a - sep,) + (a + sep,) * (m - 1) + (0, D0, 2 * D0)
        if stars:
            bearings += (v[3 * n], v[3 * n] + D0, v[3 * n] + 2 * D0)
        w = v[: 2 * n].reshape((n, 2))
        b = v[2 * n : 3 * n, None] * _circle(np.array(bearings))
        c = np.sqrt(r) * _circle(np.array((0, g, h)))
        ps = np.concatenate((w, b), axis=1)
        cs = np.concatenate((c, np.zeros_like(c)), axis=1)
        full = np.concatenate((ps, cs))
        dij = np.sum((full[ij[0]] - full[ij[1]]) ** 2, axis=1)
        edges = np.sum((ps[list(ex)] - ps[list(ey)]) ** 2, axis=1)
        scores = ps @ cs.T
        correct = scores[np.arange(n), own, None] - scores[np.arange(n)[:, None], oth]
        return np.concatenate(
            (
                r - np.sum(ps**2, axis=1),
                1 - dij,
                edges - bound,
                correct.flatten() - 1e-7,
                (pi - h + g,),
            ),
        )

    rand = np.random.default_rng(37)
    limits = (
        ((-0.58, 0.58),) * (2 * n)
        + ((0.250001, 0.575),) * n
        + (
            (-pi, pi),
            (pi / 3, pi / 2),
            (0.3042, 1 / 3),
            (1.5, 2.6),
            (3.7, 4.75),
            (0, 1),
        )
    )
    if stars:
        limits = (*limits[:-6], (-pi, pi), *limits[-6:])
    best = 0.0
    for i in range(STARTS):
        w = _circle(D0 * np.array(owner_ids) + rand.normal(0, 0.4, n))
        extra = (rand.uniform(-pi, pi),) if stars else ()
        v = np.concatenate(
            (
                (0.40 * w).flatten(),
                rand.uniform(0.27, 0.36, n),
                extra,
                (2 * pi * i / STARTS - pi, pi / 3, 0.31, D0, 2 * D0, 0.8),
            ),
        )
        res = minimize(
            _obj,
            v,
            constraints=({"type": "ineq", "fun": con},),
            bounds=limits,
            method="SLSQP",
            options={"maxiter": 180, "ftol": 1e-9},
        )
        current = -float(res.fun)
        best = max(best, current) if float(min(con(res.x))) > FEAS_TOL else best
        if best > CANDIDATE:
            stdout.write(f"Numerical candidate: {tuple(float(x) for x in res.x)}\n")
            break
    stdout.write(f"{split=}, {stars=}: screened d²={best:.10f}; target 0.998001\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    cases = parser.add_mutually_exclusive_group()
    cases.add_argument("--split", action="store_true", help="test one tied ray")
    cases.add_argument("--stars", action="store_true", help="test opposite-owner stars")
    args = parser.parse_args()
    _run(split=args.split, stars=args.stars)
