#!/usr/bin/env python3
"""Numerical proposal for the signed-mass relaxation of symmetric mixing."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from itertools import combinations, product
from sys import argv
from typing import Protocol
from warnings import filterwarnings

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import OptimizeWarning, linprog  # type: ignore[import-untyped]

from pool import require
from rank3_probe import lifts

type Vec = NDArray[np.float64]


class Result(Protocol):
    x: Vec
    success: bool
    fun: float


def main() -> None:
    filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)
    gen = argv[1:] == ["--general"]
    n = 27 if gen else 21
    bs = np.eye(n)
    c = np.zeros((4, 4, n))
    c[:3, :3] = bs[:9].reshape(3, 3, n)
    c[3, :3] = -np.sum(c[:3, :3], axis=0)
    c[:, 3] = -np.sum(c[:, :3], axis=1)
    es = np.zeros((2, 4, 4, n))
    extra: list[Vec] = []
    if gen:
        for k in range(2):
            es[k, :3, :3] = bs[9+9*k:18+9*k].reshape(3, 3, n)
            es[k, 3, :3] = -np.sum(es[k, :3, :3], axis=0)
            es[k, :, 3] = -np.sum(es[k, :, :3], axis=1)
        extra.extend(es[k, i, j] for k, i, j in product(range(2), range(4), range(4)) if i != j)
    else:
        for l, (i, j) in enumerate(combinations(range(4), 2)):
            for k in range(2):
                d = bs[9 + 6 * k + l]
                es[k, i, j] = es[k, j, i] = d
                es[k, i, i] -= d
                es[k, j, j] -= d
    base: list[Vec] = extra.copy()
    for a, b, _ in lifts():
        p = np.array([float(sum(w) / 2) for w in a])
        q = np.array([float(sum(w) / 2) for w in b])
        for j in range(4):
            if gen:
                if p[j] == 0:
                    base.append(p @ es[0, :, j] + q @ c[:, j])
                if q[j] == 0:
                    base.append(q @ es[1, j, :] + p @ c[j, :])
            else:
                if p[j] == 0:
                    base.extend(p @ es[0, :, j] + s * (q @ c[:, j]) for s in (-1, 1))
                if q[j] == 0:
                    base.extend(q @ es[1, :, j] + s * (p @ c[j, :]) for s in (-1, 1))
    diag = -np.stack(tuple(tuple(es[k, i, i] for i in range(4)) for k in range(2)))
    norm = np.sum(diag.reshape(8, n), axis=0)

    def run(obj: Vec, rows: list[Vec]) -> Result:
        r: Result = linprog(-obj, A_ub=-np.stack(rows), b_ub=np.zeros(len(rows)),
                            A_eq=np.array([norm]), b_eq=[1],
                            bounds=[(None, None)] * n if gen else [(None, None)] * 9 + [(0, None)] * 12,
                            method="highs", options={"threads": 1})
        return r

    total = 0.0
    candidates: list[Vec] = []
    for i, j in product(range(4), repeat=2):
        opts = [run(s * c[i, j], base) for s in (-1, 1)]
        if gen and not all(x.success for x in opts):
            print("general affine relaxation unbounded at", i, j)
            return
        require(all(x.success for x in opts), "bound LP")
        total += max(-x.fun for x in opts)
        candidates.extend(x.x for x in opts)
    print("coordinate triangle bound", total, "versus required", 17 / 5)
    for side in (c, c.transpose(1, 0, 2)):
        bounds = []
        for k in range(4):
            opts = [run(np.array(s) @ side[k], base) for s in product((-1, 1), repeat=4)]
            require(all(x.success for x in opts), "row or column bound LP")
            bounds.append(max(-x.fun for x in opts))
        print("row/column triangle bound", sum(bounds), bounds)
    score = max(float(np.sum(np.abs(c @ p))) for p in candidates)
    print("candidate relaxation norm", score)
    sheets = {
        tuple(np.where(c @ p > 0, 1, -1).ravel().tolist())
        for p in candidates
    }
    rng = np.random.default_rng(623)
    for _ in range(128):
        m = rng.integers(0, 2, size=(4, 4)) * 2 - 1
        sheets.add(tuple(m.ravel().tolist()))
    for s in sorted(sheets):
        mat = np.array(s, dtype=np.float64).reshape(4, 4)
        t = mat[:, :, None] * c
        rows = base + list(t.reshape(16, n))
        rows.extend(np.sum(t, axis=0) - 6.8 * diag[0])
        rows.extend(np.sum(t, axis=1) - 6.8 * diag[1])
        ans = run(np.zeros(n), rows)
        if ans.success:
            print("surviving necessary sheet", s, "with L1", np.sum(np.abs(c @ ans.x)))
            break
    else:
        print("no survivor in", len(sheets), "sheets only")


if __name__ == "__main__":
    main()
