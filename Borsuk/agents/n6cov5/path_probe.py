"""Heuristic smallest-loop search; no floating-point exclusion is certified."""

from argparse import ArgumentParser
from itertools import combinations

import numpy as np
from scipy.optimize import Bounds, minimize

from probe import C, CONTACTS, H, LENDERS, N, Array, axis_frame, sq


# Two ends of a dedicated unit edge, followed by their forced lenders.
TEMPLATES = {
    "triangle": ((1, 1, 0), ((1,), (0,), (0, 1)), ((0, 1), (0, 2), (1, 2))),
    "triangle1": ((1, 1, 0), ((1,), (2,), (1, 2)), ((0, 1), (0, 2), (1, 2))),
    "triangle0": ((1, 1, 0), ((0,), (0,), (0,)), ((0, 1), (0, 2), (1, 2))),
    "triangle2": ((1, 1, 0), ((1,), (1,), (1,)), ((0, 1), (0, 2), (1, 2))),
    "path": ((1, 1, 0, 0), ((1,), (0,), (1,), (0,)), ((0, 1), (0, 2), (1, 3))),
    "cuts": ((-1, -1, 1, 1), ((0,), (0,), (), ()), ((0, 1), (2, 3))),
}


def search(name: str, starts: int, phase: float, phase_width: float) -> None:
    mode, labels, edges = TEMPLATES[name]
    size = len(mode)
    i, j = zip(*edges, strict=True)
    a, b = np.array(i), np.array(j)
    others = tuple(set(combinations(range(size), 2)) - set(edges))
    r, s = zip(*others, strict=True) if others else ((), ())
    ties = [(i, js[0], j) for i, js in enumerate(labels) for j in js[1:]]
    proj = np.eye(3) - np.outer(N, N)
    push = np.vstack((proj / 7, proj))
    sources = np.vstack((CONTACTS, LENDERS))

    def value(params: Array) -> tuple[Array, Array, Array, Array]:
        x = params[:-2].reshape(size, 6)
        frame = axis_frame(float(params[-2]))
        return x, x[:, 3:] @ frame.T, x[:, :3] @ H.T, x @ push

    def inequalities(params: Array) -> Array:
        x, d, c, tan = value(params)
        return (
            np.r_[
                3 / 8 - sq(x),
                1 - sq(x[:, None] - sources).ravel(),
                3 / 4 - sq(x - C) - np.sqrt(sq(tan) * (49 / 50) + 1e-24),
                sq(x[:, 3:]) - (5 / 32) ** 2,
                [d[i, j] - d[i, k] for i, j in enumerate(mode) if j >= 0 for k in range(4) if k != j],
                [c[i, js[0]] - c[i, k] for i, js in enumerate(labels) if js for k in range(4) if k not in js],
                1 - sq(x[list(r)] - x[list(s)]),
                np.r_[.10-x[:2,3:] @ N, x[2:,3:] @ N-.17] if name == "cuts" else [],
            ]
            - params[-1]
        )

    def equalities(params: Array) -> Array:
        x, _, c, _ = value(params)
        return np.r_[sq(x[a] - x[b]) - 1, [c[i, j] - c[i, k] for i, j, k in ties]]

    def target(params: Array) -> float:
        return -float(params[-1])

    rng = np.random.default_rng(23711)
    best = -10.0
    start_frame = axis_frame(phase)
    for k in range(starts):
        z0 = np.column_stack((0.2 * H[[c[0] if c else 0 for c in labels]] / np.sqrt(3), 0.23 * start_frame[list(mode)]))
        z0 += rng.normal(0, 0.20, z0.shape)
        if k == 0 and name in {"triangle", "path"}:
            z0[:3] = [[.033,.016,-.392,-.144,-.127,.298],[.015,.015,.354,.021,.463,.037],[.17,.12,-.12,-.281,-.281,-.240]]
            if size == 4:
                z0[2] = [.136,-.134,.121,.319,.306,-.249]
                z0[3] = [.15,.148,-.135,-.281,-.281,-.240]
        if k == 0 and name == "cuts":
            z0 = np.array(((.176,-.176,.176,-.189,.296,-.189),(.0,.435,.0,.118,-.317,.118),(.333,.177,.198,-.035,.438,-.035),(-.226,-.063,-.150,-.056,-.056,.480)))
        fit = minimize(
            target,
            np.r_[z0.ravel(), phase, -0.4],
            method="SLSQP",
            bounds=Bounds([-0.8] * (6 * size) + [phase - phase_width, -1], [0.8] * (6 * size) + [phase + phase_width, 1]),
            constraints=({"type": "ineq", "fun": inequalities}, {"type": "eq", "fun": equalities}),
            options={"maxiter": 80, "ftol": 1e-9},
        )
        if float(fit.x[-1]) > best and np.max(np.abs(equalities(fit.x))) < 3e-7 and np.min(inequalities(fit.x)) > -3e-7:
            best = float(fit.x[-1])
            print(name, "slack", best, "phase", fit.x[-2], "points", fit.x[:-2].reshape(size, 6), flush=True)
        if best > 2e-6:
            break


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("template", choices=TEMPLATES)
    p.add_argument("--starts", type=int, default=6)
    p.add_argument("--phase", type=float, default=0.0)
    p.add_argument("--width", type=float, default=1.0471975511965977)
    args = p.parse_args()
    search(args.template, args.starts, args.phase, args.width)
