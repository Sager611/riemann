"""Numerical discriminant: test the whole core and its two forced joins separately."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations
from math import pi

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

type F = NDArray[np.float64]
D = 2 * pi / 3
AA = tuple((i, j) for i in (1, 2) for j in (4, 5))
CC = tuple((i, j) for i in (0, 3) for j in (6, 7))
SOFT = ((0, 4), (0, 5), (1, 7), (2, 7), (3, 6), (3, 7), (4, 6), (5, 6))
POLE = ((0, 8), (1, 8), (2, 7), (3, 6), (3, 7), (3, 8), (4, 6), (5, 6), (5, 7), (5, 8))


def _circle(theta: F) -> F:
    return np.stack((np.cos(theta), np.sin(theta)), axis=-1)


def _objective(v: F) -> float:
    return -float(v[-1])


def run(case: str, starts: int) -> None:
    edges = {"both": (*AA, *CC), "ab": AA, "three": (AA[0], AA[2], AA[3]), "c": CC,
             "near_c": (AA[2], *CC), "soft": SOFT, "pole": POLE}[case]
    vs = tuple(sorted({v for e in edges for v in e}))
    n = len(vs)
    own = np.array([v // 3 for v in vs], dtype=np.int64)
    other = np.array([[j for j in range(3) if j != k] for k in own], dtype=np.int64)
    all_i, all_j = (np.array(a, dtype=np.int64) for a in zip(*combinations(range(n + 3), 2), strict=True))
    i, j = (np.array([vs.index(v) for v in a], dtype=np.int64) for a in zip(*edges, strict=True))

    def constraints(v: F) -> F:
        a, b, r, g, h, bound = v[-6:]
        theta = np.array((-a, D-a, 2*D-a, b, D+b, 2*D+b, D, 2*D))
        phase = (a+b-pi/3,)
        if case == "soft":
            pole = float(v[-7])
            theta = np.array((0., D, 2*D, a, D+a, 2*D+a, pole, b))
            phase = (pole-b-D, 2*D-pole+b)
        elif case == "pole":
            shift, pole = v[-8:-6]
            theta = np.array((0., D, 2*D, shift, D+shift, 2*D+shift, pole, pole+D+a, pole+D+b))
            phase = (b-a,)
        w = v[:2*n].reshape(n, 2)
        coords = np.concatenate((w, v[2*n:3*n, None] * _circle(theta[list(vs)])), axis=1)
        p = np.sqrt(r) * _circle(np.array((0., g, h)))
        full = np.concatenate((coords, np.column_stack((p, np.zeros((3, 2))))))
        scores = w @ p.T
        return np.concatenate((
            r - np.sum(coords**2, axis=1),
            1 - np.sum((full[all_i] - full[all_j])**2, axis=1),
            np.sum((coords[i]-coords[j])**2, axis=1) - bound,
            (scores[np.arange(n), own, None] - scores[np.arange(n)[:, None], other]).flatten(),
            (*phase, pi-h+g),
        ))

    rand = np.random.default_rng(72)
    bounds = ((-.58, .58),)*(2*n) + ((.25, .58),)*n + (
        (0., pi/3), (0., pi/3), (.3042, .329), (1.7, 2.35), (3.9, 4.65), (0., 1.),
    )
    if case == "soft":
        bounds = (*bounds[:-6], (pi/3, pi), (0., pi/3), (-D, 0.), *bounds[-4:])
    elif case == "pole":
        bounds = (*bounds[:-6], (0., pi/3), (-pi, pi), (0., D), (0., D), *bounds[-4:])
    best = 0.
    for _ in range(starts):
        extra = (1.7, .85, -.75) if case == "soft" else tuple(rand.uniform(pi/6, pi/3, 2))
        if case == "pole":
            extra = (1., .087, .175, 1.34)
        start = np.concatenate((
            (.40*_circle(D*own + rand.normal(0, .6, n))).flatten(),
            rand.uniform(.25, .48, n),
            (*extra, .314, D, 2*D, .8),
        ))
        res = minimize(_objective, start, constraints=({"type": "ineq", "fun": constraints},),
                       bounds=bounds, method="SLSQP", options={"maxiter": 240, "ftol": 2e-10})
        value = -float(res.fun)
        if value > best and float(min(constraints(res.x))) > -1e-8:
            best = value
            print(f"{case}: {value:.10f}  angle/contact/radius {res.x[-6:-1]}")  # noqa: T201
            if best > .998001 or case in ("ab", "three"):
                print(res.x.tolist())  # noqa: T201
            if best > .998001:
                return
    print(f"{case}: numerical best {best:.10f}")  # noqa: T201


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("ab", "three", "c", "both", "near_c", "soft", "pole"))
    parser.add_argument("--starts", type=int, default=5)
    args = parser.parse_args()
    run(args.case, args.starts)
