#!/usr/bin/env python3
"""Generate and refine the numerical parameter search; run here."""

from itertools import product
from math import sqrt
from os import getenv
from pathlib import Path
from sys import argv

import numpy as np
from numpy.typing import NDArray

Vector = NDArray[np.float64]
Row = tuple[int, float, int]
ROWS: list[Row] = (
    [(3, r, c) for r, c in product((0.30, 0.31, 0.32, 1 / 3), range(3))]
    + [(4, r, c) for r, c in product((0.34, 0.36), range(2))]
    + [(5, 0.38, 0)]
)
RESTRICTED = getenv("EXTRA_CHORD") == "1"
if RESTRICTED:
    ROWS = [(3, r, 2) for r in (0.30, 0.31, 0.32, 1 / 3)]
TRI = 3
CANDIDATES = 24
REFINE = 8


def _regular(m: int, r: float) -> Vector:
    p = np.zeros((m, 5))
    p[:, : m - 1] = np.linalg.qr(np.eye(m) - 1 / m)[0][:, : m - 1] * sqrt(
        r * m / (m - 1),
    )
    return p


def _shape(case: Row, j: int, rng: np.random.Generator) -> Vector:
    m, r, _ = case
    if m == TRI:
        cap = 2 * np.arcsin(1 / (2 * sqrt(r)))
        w = np.array([[1 / 3, 1 / 3, 1 / 3], [1, 0, 0], [0.5, 0.5, 0]])[j % 3]
        if j >= CANDIDATES // 2:
            w = rng.dirichlet(np.full(3, 0.6))
        gaps = cap - (3 * cap - 2 * np.pi) * w
        angle = np.array([0, gaps[0], gaps[0] + gaps[1]])
        p = np.zeros((m, 5))
        p[:, 0] = np.cos(angle) * sqrt(r)
        p[:, 1] = np.sin(angle) * sqrt(r)
        return p
    p = _regular(m, r)
    if j % 6 == 0:
        return p
    delta = np.zeros_like(p)
    delta[:, : m - 1] = rng.normal(size=(m, m - 1))

    def move(f: float) -> Vector:
        q = p + f * delta
        return sqrt(r) * q / np.linalg.norm(q, axis=1)[:, None]

    left, right = 0.0, 1.0
    for _ in range(45):
        t = (left + right) / 2
        q = move(t)
        coeff = np.linalg.solve(np.vstack((q[:, : m - 1].T, np.ones(m))), np.eye(m)[-1])
        if min(coeff) > 0 and np.max(np.linalg.norm(q[:, None] - q, axis=2)) <= 1:
            left = t
        else:
            right = t
    return move(left * (1 if j % 2 else rng.random()))


def _sites(p: Vector, v: Vector) -> Vector:
    n = len(p)
    if not len(v):
        return p
    axes = np.eye(5)[n - 1 : n - 1 + len(v)] / 2
    return np.vstack((p, v + axes, v - axes))


def _valid(q: Vector, r: float) -> bool:
    return bool(
        np.max(np.sum(q * q, axis=1)) <= r + 2e-14
        and np.max(np.linalg.norm(q[:, None] - q, axis=2)) <= 1 + 2e-14,
    )


def _extend(p: Vector, v: Vector, r: float, gain: float) -> Vector:
    m = len(p)
    for i, w in enumerate(v):
        w[m - 1 + i] = 0
    if RESTRICTED:
        v[0, m] = 0
    elif len(v) == 1:
        height = np.linalg.norm(v[0, m:])
        v[0, m:] = 0
        v[0, m] = height
    left, right = 0.0, 1.0
    for _ in range(45):
        x = (left + right) / 2
        if _valid(_sites(p, x * v), r):
            left = x
        else:
            right = x
    return _sites(p, left * gain * v)


def _initial(case: Row, j: int, rng: np.random.Generator) -> Vector:
    m, r, c = case
    p = _shape(case, j, rng)
    if not c:
        return p
    v = rng.normal(size=(c, 5))
    if j < TRI:
        v.fill(0)
    elif j < 2 * TRI:
        v.fill(0)
        v[:, 4] = 1
    elif j < 4 * TRI:
        v[0] = p[0] if j < 3 * TRI else -p[0]
        if c > 1:
            v[1] = v[0] if j % 2 else p[1]
    elif c > 1 and j % 2:
        v[1] = v[0]
    for i, w in enumerate(v):
        w[m - 1 + i] = 0
        if np.linalg.norm(w) > 0:
            v[i] /= np.linalg.norm(w)
    return _extend(p, v, r, 1 if j % 4 else rng.random())


def _refine(
    case: Row,
    p: Vector,
    q: Vector,
    j: int,
    rng: np.random.Generator,
) -> Vector:
    m, r, c = case
    if not c:
        return p
    v = (q[m : m + c] + q[m + c :]) / 2
    v += rng.normal(size=v.shape) * (0.04 if j % 2 else 0.12)
    return _extend(p, v, r, 1 if j % 2 else 0.95)


def _emit(key: int, case: Row, p: Vector) -> str:
    m, r, c = case
    coeff = np.linalg.solve(np.vstack((p[:m, : m - 1].T, np.ones(m))), np.eye(m)[-1])
    if not _valid(p, r) or min(coeff) <= 0:
        raise ArithmeticError
    return f"{key} {m} 5 {r} {m + 2 * c} " + " ".join(map(str, p.ravel())) + "\n"


def _read(name: str) -> dict[int, Vector]:
    result = {}
    for line in Path(name + ".dat").read_text().splitlines():
        words = line.split()
        result[int(words[0])] = np.array(words[5:], float).reshape(-1, 5)
    return result


def _scores(name: str) -> dict[int, int]:
    result = {}
    for line in Path(name + ".log").read_text().splitlines():
        nums = list(map(int, line.split()))
        result[nums[0]] = nums[-1]
    return result


def _generate(phase: str, groups: range) -> None:
    old = {} if phase == "screen" else _read("screen")
    scores = {} if phase == "screen" else _scores("screen")
    if phase == "elite":
        old.update(_read("mutate"))
        scores.update(_scores("mutate"))
    with Path(phase + ".dat").open("w") as out:
        for i in groups:
            case = ROWS[i]
            rng = np.random.default_rng(815 + i)
            base = 1000 * (i + 1)
            if phase == "screen":
                n = 1 if case == (3, 1 / 3, 0) else CANDIDATES
                out.writelines(
                    _emit(base + j, case, _initial(case, j, rng)) for j in range(n)
                )
                continue
            keys = sorted(
                (key for key in old if key // 1000 == i + 1),
                key=scores.__getitem__,
                reverse=True,
            )
            if phase == "elite":
                out.writelines(_emit(key, case, old[key]) for key in keys[:2])
            elif len(keys) > 1:
                for j in range(REFINE):
                    parent = old[keys[j % 3]]
                    p = (
                        parent[: case[0]]
                        if case[2] and j % 2
                        else _shape(case, 100 + j, rng)
                    )
                    out.write(
                        _emit(base + 100 + j, case, _refine(case, p, parent, j, rng)),
                    )


if __name__ == "__main__":
    _generate(argv[1], range(len(ROWS)))
