"""Heuristic exact-unit template proposer; no certificate depends on it."""

from argparse import ArgumentParser
from itertools import permutations

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import Bounds, minimize


type Array = NDArray[np.float64]

H = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)), dtype=float)
CONTACTS = np.column_stack((H / np.sqrt(8.0), np.zeros((4, 3))))
N = H[0] / np.sqrt(3.0)
C = np.r_[0.03 * H[0], 0.201 * H[0]]
V = np.array(sorted(set(permutations((9, 9, -18)))), dtype=float) / 500
LENDERS = np.column_stack((0.13 * H[0] - 7 * V, (0.201 - np.sqrt(519) / 50) * H[0] + V))


def sq(v: Array) -> Array:
    return np.sum(v * v, axis=-1)


def axis_frame(p: float) -> Array:
    z = -H
    return (z @ N)[:, None] * N + np.cos(p) * (z - (z @ N)[:, None] * N) + np.sin(p) * np.cross(N, z)


def pilot(gate: str, starts: int, phase: float) -> None:
    mode, labels, pairs = {
        "direct": ((0, 0), (0, 0), ((0, 1),)),
        "triangle": ((1, 1, 0), (1, 2, -1), ((0, 1), (0, 2), (1, 2))),
        "path": ((1, 1, 0, 0), (1, 2, 1, 2), ((0, 1), (0, 2), (1, 3))),
    }[gate]
    size = len(mode)
    frame = axis_frame(phase)
    a, b = list(zip(*pairs, strict=True))
    unused = [(i, j) for i in range(size) for j in range(i + 1, size) if (i, j) not in pairs]
    ia, ib = list(zip(*unused, strict=True)) if unused else ((), ())

    def constraints(params: Array) -> Array:
        x, t = params[:-1].reshape(size, 6), params[-1]
        tangent = x[:, 3:] + x[:, :3] / 7
        tangent = tangent - (tangent @ N)[:, None] * N
        scores, nearest = x[:, 3:] @ frame.T, x[:, :3] @ H.T
        return np.r_[
            3 / 8 - sq(x),
            1 - sq(x[:, None, :] - CONTACTS).ravel(),
            1 - sq(x[:, None, :] - LENDERS).ravel(),
            3 / 4 - sq(x - C) - np.sqrt(sq(tangent) * (49 / 50) + 1e-24),
            sq(x[:, 3:]) - (5 / 32) ** 2,
            [scores[i, j] - scores[i, k] for i, j in enumerate(mode) for k in range(4) if k != j],
            [nearest[i, j] - nearest[i, k] for i, j in enumerate(labels) if j >= 0 for k in range(4) if k != j],
            1 - sq(x[list(ia)] - x[list(ib)]),
        ] - t

    def exact_edges(params: Array) -> Array:
        x = params[:-1].reshape(size, 6)
        dist = sq(x[list(a)] - x[list(b)]) - 1
        return np.r_[dist, x[2, :3]] if gate == "triangle" else dist

    rng = np.random.default_rng(432359)
    best = -10.0
    for _ in range(starts):
        x = np.column_stack((0.25 * H[np.maximum(labels, 0)] / np.sqrt(3), frame[list(mode)] * 0.23))
        x += rng.normal(0, 0.17, (size, 6))
        out = minimize(
            lambda v: -v[-1],
            np.r_[x.ravel(), -0.3],
            method="SLSQP",
            bounds=Bounds([-0.7] * (size * 6) + [-1], [0.7] * (size * 6) + [1]),
            constraints=({"type": "ineq", "fun": constraints}, {"type": "eq", "fun": exact_edges}),
            options={"maxiter": 130, "ftol": 1e-11},
        )
        if np.max(np.abs(exact_edges(out.x))) <= 1e-7 and np.min(constraints(out.x)) >= -1e-7:
            if out.x[-1] > best:
                best = float(out.x[-1])
                print(gate, "slack", best, np.array2string(out.x[:-1].reshape(size, 6), precision=9), flush=True)
            if best > 1e-6:
                break


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("gate", choices=("direct", "triangle", "path"))
    parser.add_argument("--starts", type=int, default=12)
    parser.add_argument("--phase", type=float, default=0.0)
    args = parser.parse_args()
    pilot(args.gate, args.starts, args.phase)
