"""Numerical motif proposer; an unsuccessful run is not an exclusion."""

from argparse import ArgumentParser
from itertools import combinations, permutations

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import Bounds, minimize

type Array = NDArray[np.float64]
type Edge = tuple[int, int]

H = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)), dtype=float)
N = H[0] / np.sqrt(3)
CENTER = np.r_[0.03 * H[0], 0.201 * H[0]]
V = np.array(sorted(set(permutations((9, 9, -18)))), dtype=float) / 500
FIXED = np.vstack((np.c_[H / np.sqrt(8), np.zeros((4, 3))], np.c_[0.13 * H[0] - 7 * V, (0.201 - np.sqrt(519) / 50) * H[0] + V]))
PROJ = np.eye(3) - np.outer(N, N)
BASE = np.array(((.152, .152, -.136, -.281, -.281, -.240), (.015, .015, .354, .021, .463, .037), (.033, .016, -.392, -.144, -.127, .298), (.138, -.138, .122, .319, .306, -.249)))


def sq(v: Array) -> Array:
    return np.sum(v * v, axis=-1)


def frame(phase: float) -> Array:
    return ((-H @ N)[:, None] * N - np.cos(phase) * (H @ PROJ) - np.sin(phase) * np.cross(N, H))


def propose(modes: tuple[int, ...], labels: tuple[int, ...], edges: tuple[Edge, ...], phase_width: float, starts: int) -> None:
    n = len(modes)
    i, j = np.array(edges).T
    k, l = np.array(sorted(set(combinations(range(n), 2)) - set(edges))).T
    rows = np.arange(n)[:, None]
    m = np.array(modes)
    a = np.array(labels)
    other_m = np.array([[j for j in range(4) if j != mode] for mode in modes])
    other_a = np.array([[j for j in range(4) if j != label] for label in labels])

    def inequalities(value: Array) -> Array:
        x = value[:-2].reshape(n, 6)
        w, b = x[:, :3], x[:, 3:]
        tc, fc = w @ H.T, b @ frame(float(value[-2])).T
        return np.r_[
            3 / 8 - sq(x),
            1 - sq(x[:, None, :] - FIXED).ravel(),
            3 / 4 - sq(x - CENTER) - np.sqrt(sq((b + w / 7) @ PROJ) * .98 + 1e-22),
            sq(b) - (5 / 32) ** 2,
            (tc[np.arange(n), a][:, None] - tc[rows, other_a]).ravel(),
            (fc[np.arange(n), m][:, None] - fc[rows, other_m]).ravel(),
            1 - sq(x[k] - x[l]),
        ] - value[-1]

    def equality(value: Array) -> Array:
        x = value[:-2].reshape(n, 6)
        return sq(x[i] - x[j]) - 1

    rng = np.random.default_rng(2017127 + sum(labels) + starts)
    best = -1.0
    for step in range(starts):
        x0 = np.c_[.13 * H[a], .19 * frame(0.0)[m]] + rng.normal(0, .18, (n, 6))
        if n >= 4 and labels[:4] == (0, 0, 1, 1) and modes[:4] == (0, 1, 1, 3):
            x0[:4] = BASE + rng.normal(0, .055, BASE.shape)
        if n == 4 and step < starts // 2:
            x0[1:3] = BASE[1:3] + rng.normal(0, .12, (2, 6))
            x0[0] = BASE[0] + rng.normal(0, .1, 6)
            x0[3, 3:] = BASE[0, 3:] + rng.normal(0, .13, 3)
        f = minimize(
            lambda v: -float(v[-1]), np.r_[x0.ravel(), 0, -.2], method="SLSQP",
            bounds=Bounds([-0.7] * (n * 6) + [-phase_width, -1], [0.7] * (n * 6) + [phase_width, 1]),
            constraints=({"type": "ineq", "fun": inequalities}, {"type": "eq", "fun": equality}),
            options={"maxiter": 95, "ftol": 1e-10},
        )
        if float(f.x[-1]) > best and np.min(inequalities(f.x)) >= -1e-7 and np.max(np.abs(equality(f.x))) <= 1e-7:
            best = float(f.x[-1])
            if best > 1e-6:
                print(modes, labels, "slack", best, "roll", float(f.x[-2]))
                print(np.array2string(f.x[:-2].reshape(n, 6), precision=11), flush=True)
                return
    print(modes, labels, "best (numerical)", best, flush=True)


def main() -> None:
    p = ArgumentParser()
    p.add_argument("motif", choices=("fork", "path", "prefix", "bridge", "repeat"))
    p.add_argument("--starts", type=int, default=5)
    p.add_argument("--width", type=float, default=0)
    args = p.parse_args()
    if args.motif == "fork":
        templates = [((0, 1, 1, 0), label) for label in ((0, 0, 1, 1), (0, 0, 2, 2), (1, 1, 2, 2), (2, 2, 3, 3))]
    elif args.motif == "path":
        templates = [((0, 1, 1, 3, 3, 0), label) for label in ((0, 0, 1, 1, 2, 2), (0, 0, 1, 1, 3, 3), (1, 1, 2, 2, 3, 3), (1, 1, 0, 0, 2, 2))]
    elif args.motif == "prefix":
        templates = [((0, 1, 1, 3, 3), label) for label in ((0, 0, 1, 1, 2), (0, 0, 1, 1, 3), (0, 0, 2, 2, 1), (0, 0, 1, 1, 0))]
    elif args.motif == "bridge":
        templates = [((1, 1, 3, 3), label) for label in ((0, 1, 1, 2), (1, 0, 0, 2), (1, 2, 2, 3), (0, 1, 1, 0))]
    else:
        templates = [((0, 1, 1, 3, 3, 0), label) for label in ((0, 0, 1, 1, 0, 0), (0, 0, 1, 1, 1, 1), (1, 1, 0, 0, 1, 1), (1, 1, 2, 2, 1, 1))]
    for modes, labels in templates:
        propose(modes, labels, tuple(zip(range(len(modes) - 1), range(1, len(modes)), strict=True)), args.width, args.starts)


if __name__ == "__main__":
    main()
