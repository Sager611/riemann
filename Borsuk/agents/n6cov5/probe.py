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
    return (
        (z @ N)[:, None] * N
        + np.cos(p) * (z - (z @ N)[:, None] * N)
        + np.sin(p) * np.cross(N, z)
    )


def pilot(gate: str, starts: int, phase: float, *, swap: bool) -> None:
    mode, labels, pairs = {
        "direct": ((0, 0), (0, 0), ((0, 1),)),
        "dd": ((1, 1), (-1, -1), ((0, 1),)),
        "borrow": ((1, 1, 0), (1, -1, 1), ((0, 1), (0, 2))),
        "free": ((1, 1, -1, -1), (1, 0, 1, 0), ((0, 1), (0, 2), (1, 3))),
        "triangle": ((1, 1, 0), (1, 2, -1), ((0, 1), (0, 2), (1, 2))),
        "path": ((1, 1, 0, 0), (1, 2, 1, 2), ((0, 1), (0, 2), (1, 3))),
    }[gate]
    if swap and gate == "path":
        labels = (1, 0, 1, 0)
    size = len(mode)
    frame = axis_frame(phase)
    a, b = list(zip(*pairs, strict=True))
    unused = [
        (i, j) for i in range(size) for j in range(i + 1, size) if (i, j) not in pairs
    ]
    ia, ib = list(zip(*unused, strict=True)) if unused else ((), ())

    def constraints(params: Array) -> Array:
        x, t = params[:-1].reshape(size, 6), params[-1]
        tangent = x[:, 3:] + x[:, :3] / 7
        tangent = tangent - (tangent @ N)[:, None] * N
        scores, nearest = x[:, 3:] @ frame.T, x[:, :3] @ H.T
        return (
            np.r_[
                3 / 8 - sq(x),
                1 - sq(x[:, None, :] - CONTACTS).ravel(),
                1 - sq(x[:, None, :] - LENDERS).ravel(),
                3 / 4 - sq(x - C) - np.sqrt(sq(tangent) * (49 / 50) + 1e-24),
                sq(x[:, 3:]) - (5 / 32) ** 2,
                [
                    scores[i, j] - scores[i, k]
                    for i, j in enumerate(mode)
                    if j >= 0
                    for k in range(4)
                    if k != j
                ],
                [
                    nearest[i, j] - nearest[i, k]
                    for i, j in enumerate(labels)
                    if j >= 0
                    for k in range(4)
                    if k != j
                ],
                1 - sq(x[list(ia)] - x[list(ib)]),
            ]
            - t
        )

    def exact_edges(params: Array) -> Array:
        x = params[:-1].reshape(size, 6)
        dist = sq(x[list(a)] - x[list(b)]) - 1
        return np.r_[dist, x[2, :3]] if gate == "triangle" else dist

    rng = np.random.default_rng(432359)
    best = -10.0
    for step in range(starts):
        x = np.column_stack(
            (0.25 * H[np.maximum(labels, 0)] / np.sqrt(3), frame[list(mode)] * 0.23)
        )
        x += rng.normal(0, 0.17, (size, 6))
        if step == 0 and swap and gate == "path":
            x = np.array(
                (
                    (0.033, 0.016, -0.392, -0.144, -0.127, 0.298),
                    (0.015, 0.015, 0.354, 0.021, 0.463, 0.037),
                    (0.138, -0.138, 0.122, 0.319, 0.306, -0.249),
                    (0.152, 0.152, -0.136, -0.281, -0.281, -0.240),
                )
            )
        out = minimize(
            lambda v: -v[-1],
            np.r_[x.ravel(), -0.3],
            method="SLSQP",
            bounds=Bounds([-0.7] * (size * 6) + [-1], [0.7] * (size * 6) + [1]),
            constraints=(
                {"type": "ineq", "fun": constraints},
                {"type": "eq", "fun": exact_edges},
            ),
            options={"maxiter": 130, "ftol": 1e-11},
        )
        if (
            np.max(np.abs(exact_edges(out.x))) <= 1e-7
            and np.min(constraints(out.x)) >= -1e-7
        ):
            if out.x[-1] > best:
                best = float(out.x[-1])
                print(
                    gate,
                    "slack",
                    best,
                    np.array2string(out.x[:-1].reshape(size, 6), precision=9),
                    flush=True,
                )
            if best > 1e-6:
                break


def cuts(starts: int, phase: float) -> None:
    rng = np.random.default_rng(97129)
    frame = axis_frame(phase)
    for label in (-1, 0, 1):

        def inequalities(params: Array, label: int = label) -> Array:
            x, t = params[:-1].reshape(2, 6), params[-1]
            tan = x[:, 3:] + x[:, :3] / 7
            tan = tan - (tan @ N)[:, None] * N
            scores = x[:, 3:] @ frame.T if label < 0 else x[:, :3] @ H.T
            j = 1 if label < 0 else label
            return np.r_[
                3 / 8 - sq(x),
                1 - sq(x[:, None, :] - CONTACTS).ravel(),
                1 - sq(x[:, None, :] - LENDERS).ravel(),
                3 / 4 - sq(x - C) - np.sqrt(sq(tan) * (49 / 50) + 1e-24),
                sq(x[:, 3:]) - (5 / 32) ** 2,
                (
                    scores[:, j, None] - scores[:, [k for k in range(4) if k != j]]
                ).ravel(),
                (x[:, 3:] @ N - t) * (-1 if label >= 0 else 1),
            ]

        sign = -1 if label < 0 else 1
        best = 10.0
        for _ in range(starts):
            out = minimize(
                lambda v, sign=sign: sign * v[-1],
                np.r_[rng.normal(0, 0.23, 12), 0.2],
                method="SLSQP",
                bounds=Bounds([-0.7] * 13, [0.7] * 13),
                constraints=(
                    {"type": "ineq", "fun": inequalities},
                    {"type": "eq", "fun": lambda v: sq(v[:6] - v[6:12]) - 1},
                ),
                options={"maxiter": 100, "ftol": 1e-10},
            )
            if (
                sign * out.x[-1] < best
                and abs(float(sq(out.x[:6] - out.x[6:12])) - 1) < 1e-7
                and np.min(inequalities(out.x)) > -1e-7
            ):
                best = sign * float(out.x[-1])
                print(
                    "cut",
                    label,
                    sign * best,
                    np.array2string(out.x[:-1].reshape(2, 6), precision=6),
                    flush=True,
                )


def ring(starts: int) -> None:
    """Three orbits with axially fixed coordinates, one of them a pole."""
    rng = np.random.default_rng(259)
    maxima = ((1,), (0,), (0, 1))
    a, b = [0, 0, 1], [1, 2, 2]
    hub_q = LENDERS[0, 3:] @ N
    hub_r = np.sqrt(float(sq(LENDERS[0, 3:] - hub_q * N)))

    def split(value: Array) -> tuple[Array, Array, Array]:
        return value[:9].reshape(3, 3), value[9:12], np.r_[0.0, value[12:14]]

    def inequalities(value: Array) -> Array:
        w, q, r = split(value)
        rad = sq(w) + q * q + r * r
        wt = w - (w @ N)[:, None] * N
        scores = w @ H.T
        return (
            np.r_[
                3 / 8 - rad,
                1
                - sq(w[:, None] - CONTACTS[:, :3]).ravel()
                - np.repeat(q * q + r * r, 4),
                1
                - (
                    sq(w[:, None] - LENDERS[:, :3])
                    + ((q - hub_q) ** 2 + (r + hub_r) ** 2)[:, None]
                ).ravel(),
                3 / 4
                - sq(w - C[:3])
                - (q - C[3:] @ N) ** 2
                - r * r
                - np.sqrt(49 / 50) * (r + np.sqrt(sq(wt) + 1e-24) / 7),
                q * q + r * r - (5 / 32) ** 2,
                1 - 4 * r * r,
                q[0],
                q[1] + r[1] / np.sqrt(2),
                -q[2] - r[2] / (2 * np.sqrt(2)),
                [
                    scores[i, j] - scores[i, k]
                    for i, js in enumerate(maxima)
                    for j in js
                    for k in range(4)
                    if k not in js
                ],
            ]
            - value[-1]
        )

    def equalities(value: Array) -> Array:
        w, q, r = split(value)
        return np.r_[
            sq(w[a] - w[b]) + (q[a] - q[b]) ** 2 + (r[a] + r[b]) ** 2 - 1,
            w[2] @ (H[0] - H[1]),
        ]

    best = -10.0
    for _ in range(starts):
        x = np.r_[rng.normal(0, 0.15, 9), 0.3, 0.15, -0.2, 0.3, 0.23, -0.3]
        out = minimize(
            lambda v: -v[-1],
            x,
            method="SLSQP",
            bounds=Bounds([-0.6] * 12 + [0, 0, -1], [0.6] * 14 + [1]),
            constraints=(
                {"type": "ineq", "fun": inequalities},
                {"type": "eq", "fun": equalities},
            ),
            options={"maxiter": 170, "ftol": 1e-11},
        )
        if (
            out.x[-1] > best
            and np.max(np.abs(equalities(out.x))) < 1e-7
            and np.min(inequalities(out.x)) > -1e-7
        ):
            best = float(out.x[-1])
            print("ring slack", best, split(out.x), flush=True)
        if best > 1e-6:
            break


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "gate",
        choices=("direct", "dd", "borrow", "triangle", "path", "free", "ring", "cuts"),
    )
    parser.add_argument("--starts", type=int, default=12)
    parser.add_argument("--phase", type=float, default=0.0)
    parser.add_argument("--swap", action="store_true")
    args = parser.parse_args()
    if args.gate == "cuts":
        cuts(args.starts, args.phase)
    elif args.gate == "ring":
        ring(args.starts)
    else:
        pilot(args.gate, args.starts, args.phase, swap=args.swap)
