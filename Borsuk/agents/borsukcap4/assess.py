"""Adaptive rule candidate generation. Integer audited thresholds on lattice samples."""

import json
import os
import subprocess as sp
import sys
from math import isqrt
from pathlib import Path
from time import process_time

import numpy as np

from cloud import FILES, ROOT, IntArray, M, read

OUT = ROOT / "scores"
L = 10**8
NAMES4 = ["cap", "per", "axis", "free", "shift"]
NAMES5 = ["nearest", "weighted"]


def text(x: IntArray) -> str:
    return " ".join(map(str, x.ravel())) + "\n"


def masks(x: IntArray, w: IntArray, name: str, row: list[int]) -> IntArray:
    k = len(w)
    assert (name in NAMES4 and k == 4) or (name in NAMES5 and k == 5)
    assert w.max() <= L and w.min() >= -L
    slope, *params = row
    bias = np.array(params[:5], np.int64)
    levels = np.array(params[5:], np.int64)
    assert len(params) == 10 and np.max(np.abs(bias)) <= 5 * 10**14
    y = x @ w.T + bias[:k]
    if name in ("free", "axis"):
        assert abs(slope) <= 2 * L
        if name == "axis":
            assert abs(slope) == 60000000
        y = np.c_[y, slope * x[:, 3] + bias[4]]
    if name in ("cap", "per", "nearest"):
        assert np.max(np.abs(bias)) == 0
    tol = np.full(len(x), 10**8, np.int64)
    include = y >= y.max(1)[:, None] - tol[:, None]
    if name in ("per", "cap", "shift"):
        assert abs(slope) == 1 and (name == "per" or np.ptp(levels[:4]) == 0)
        low = slope * x[:, 3, None] <= levels[:4]
        include = np.c_[include & ~low, (include & low).any(1)]
    return include @ np.array([1, 2, 4, 8, 16], np.int64)


def verify(x: IntArray, w: IntArray, rows: dict[str, list[int]]) -> list[list[int]]:
    params = [masks(x, w, n, v) for n, v in rows.items()]
    raw = str(len(x)) + "\n" + text(x) + "".join(text(z) for z in params)
    output = sp.run([ROOT / "within"], input=raw, text=True, capture_output=True, check=True)
    values = [list(map(int, line.split())) for line in output.stdout.splitlines()]
    assert len(values) == len(rows)
    return values


def run(path: Path) -> None:
    out = OUT / (path.stem + ".json")
    if out.exists():
        return
    start = process_time() + os.times().children_user
    x, p = read(path)
    w = np.rint(p / 1e5).astype(np.int64)
    assert np.abs(p - 10**5 * w).max() <= 50000
    raw = f"{len(x)} {len(p)}\n" + text(w) + text(x)
    a = sp.run([ROOT / "cap"], input=raw, capture_output=True, text=True, check=True)
    rows = {line.split()[0]: list(map(int, line.split()[1:])) for line in a.stdout.splitlines()}
    assert list(rows) == (NAMES4 if len(w) == 4 else NAMES5)
    values = verify(x, w, rows)
    out.write_text(json.dumps([rows, values], separators=(",", ":")) + "\n")
    print(
        path.stem,
        len(p),
        *[(isqrt(v[0]) + 1) / M for v in values],
        round(process_time() + os.times().children_user - start, 3),
        flush=True,
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for f in [FILES[0].parent / (s + ".gz") for s in sys.argv[1:]] or FILES:
        run(f)
