#!/usr/bin/env python3
"""Independent site/colour checks and integer SAT subgraphs. Run in this directory."""

from pathlib import Path
from sys import argv, stdout

import numpy as np
from numpy.typing import NDArray

from bodies import RESTRICTED, ROWS, Vector

Grid = NDArray[np.int64]
TOLERANCE = 1e-10
SCALE = 10**7
COLOURS = 6
SEED = 815
MID = 4608
DEEP = 13824


def _load(name: str) -> dict[int, tuple[int, int, int]]:
    values = {}
    for line in Path(name + ".log").read_text().splitlines():
        key, n, seed, _, score = map(int, line.split())
        values[key] = (n, seed, score)
    return values


def _check_data(key: int, f: Vector) -> None:
    m, r, k = ROWS[key // 1000 - 1]
    p = f[:m]
    weights = np.linalg.solve(np.vstack((p[:, : m - 1].T, np.ones(m))), np.eye(m)[-1])
    err = max(
        float(abs(np.sum(p * p, axis=1) - r).max()),
        float(np.linalg.norm(weights @ p)),
        float(np.sum(f * f, axis=1).max() - r),
        float(np.linalg.norm(f[:, None] - f, axis=2).max() - 1),
    )
    if RESTRICTED:
        err = max(err, abs(float(f[m, m])))
    for j in range(k):
        x, y = f[m + j], f[m + k + j]
        err = max(
            err,
            abs(float((x + y) @ (x - y))),
            float(np.linalg.norm(x - y - np.eye(5)[m + j - 1])),
        )
    if len(f) != m + 2 * k or min(weights) <= 0 or err > TOLERANCE:
        raise ArithmeticError(key)


def _points(key: int, count: int, seed: int) -> Grid:
    return np.loadtxt(f"row-{key}-{count}-{seed}.pts", dtype=np.int64)


def _audit(key: int, f: Vector, record: tuple[int, int, int]) -> None:
    count, seed, score = record
    table = _points(key, count, seed)
    x = table[:, :5]
    y = table[:, 5]
    _, r, _ = ROWS[key // 1000 - 1]
    v = x / SCALE
    if (
        len(v) != count
        or np.max(np.sum(v * v, axis=1)) > r
        or not set(y) <= set(range(6))
    ):
        raise ArithmeticError(key)
    if np.max(np.linalg.norm(v[:, None] - f, axis=2)) > 1:
        raise ArithmeticError(key)
    for c in range(COLOURS):
        block = x[y == c]
        norms = np.sum(block * block, axis=1)
        for start in range(0, len(block), 128):
            a = block[start : start + 128]
            d = norms[start : start + 128, None] + norms - 2 * (a @ block.T)
            if np.max(d) > (score * 10000) ** 2:
                raise ArithmeticError(key)


def _all() -> None:
    raw = Path("elite.dat").read_text().splitlines()
    mid, deep = _load("mid"), _load("deep")
    if len(raw) != len(deep) or deep.keys() != mid.keys():
        raise ArithmeticError
    with Path("finalists.dat").open("w") as out:
        for i in range(len(ROWS)):
            cases = [key for key in deep if key // 1000 == i + 1]
            winner = max(cases, key=lambda key: deep[key][-1])
            for key in cases:
                row = next(line for line in raw if line.startswith(f"{key} "))
                sites = np.array(row.split()[5:], float).reshape(-1, 5)
                _check_data(key, sites)
                _audit(key, sites, mid[key])
                _audit(key, sites, deep[key])
                if not np.array_equal(
                    _points(key, MID, SEED)[:, :5],
                    _points(key, DEEP, SEED)[:MID, :5],
                ):
                    raise ArithmeticError(key)
                if key == winner:
                    out.write(row + "\n")
    stdout.write(f"audited {len(deep)} nested finalists\n")


def _second() -> None:
    data = _load("second")
    for line in Path("finalists.dat").read_text().splitlines():
        key = int(line.split()[0])
        f = np.array(line.split()[5:], float).reshape(-1, 5)
        _audit(key, f, data[key])
    stdout.write(f"audited {len(data)} independent draws\n")


if __name__ == "__main__":
    if len(argv) == 1:
        _all()
    elif argv[1] == "second":
        _second()
