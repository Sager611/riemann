"""Direct continuous support controls and numerical cell bounds."""

from __future__ import annotations

import sys
import time
from ctypes import CDLL, c_double, c_int
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
sys.path.insert(0, str(ROOT.parent / "borsukweight4"))
from core import frames

A = NDArray[np.float64]
PTR = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
LIB = CDLL(str(WORK / "local.so"))
LIB.supports.argtypes = (c_int, c_double, c_int, PTR, PTR)
LIB.supports.restype = c_double
LIB.measure.argtypes = (c_int, PTR, c_int, PTR, c_int, c_double, c_int, PTR)
LIB.measure.restype = c_int


def axes(p: A, mode: str) -> A:
    a = []
    for i, j in combinations(range(5), 2):
        v = (p[:, i] - p[:, j]) / sqrt(2.5) if mode == "edge" else (p[:, i] + p[:, j]) / sqrt(1.5)
        a.append(v)
    return np.ascontiguousarray(np.stack(a, axis=1))


def supports(kind: int, r: float, d: A) -> A:
    mix = (sqrt(r) - 0.5) / (sqrt(0.375 if kind else 1 / 3) - 0.5)
    assert 0 <= mix <= 1 + 1e-10
    x = np.empty(d.shape, dtype=float)
    err = LIB.supports(kind, mix, d.size // 4, np.ascontiguousarray(d), x)
    assert err < 1e-11 and (x * x).sum(2).max() <= r + 2e-6
    return np.concatenate((x, x - d), axis=1)


def contact(kind: int, r: float) -> A:
    if kind == 0:
        q = [[1, 0, 0, 0]]
        for k in (1, 2, 3):
            for s in (-1, 1):
                a = [-0.5, 0.0, 0.0, 0.0]
                a[k] = s * sqrt(0.75)
                q.append(a)
        return sqrt(r) * np.array(q)
    q = [[0.5, sqrt(0.125), 0.0, 0.0], [-0.5, sqrt(0.125), 0.0, 0.0]]
    for k in (2, 3):
        for s in (-1, 1):
            a = [0.0, -sqrt(0.125), 0.0, 0.0]
            a[k] = s * 0.5
            q.append(a)
    return sqrt(r / 0.375) * np.array(q)


def test(p: A, x: A, r: float, depth: int = 96) -> A:
    assert x.shape == (len(p), x.shape[1], 4)
    d = np.empty((len(p), 4))
    LIB.measure(
        len(p),
        np.ascontiguousarray(p),
        x.shape[1],
        np.ascontiguousarray(x),
        x.shape[1],
        sqrt(r),
        depth,
        d,
    )
    return d


def score(p: A, x: A) -> A:
    h = (x[:, :5] * p).sum(2)
    return np.clip(np.exp(20 * (h.sum(1) - 2.5) + 40 * h.min(1) - 19), 0.05, 20)


def numbers(v: A, w: A) -> tuple[float, ...]:
    hit = np.maximum(0, v - 1)
    ok = v == 0
    cost = (hit * w).mean()
    credit = (ok * w).mean()
    ratio = np.average(v, weights=w)
    se = np.linalg.norm((v - ratio) * w) / w.sum()
    return (v.mean(), ok.mean(), cost, credit, cost / max(credit, 1e-10), ratio, se)


def show(key: str, t: A, w: A) -> None:
    print(
        key,
        "rigid",
        round(np.average(t[:, 2], weights=w), 3),
        "amb",
        round(t[:, 1].mean(), 4),
        *(round(x, 5) for x in numbers(t[:, 0], w)),
        round(np.average(t[:, 0] + t[:, 1], weights=w), 5),
        flush=True,
    )


def prep(p: A, kind: int, r: float) -> dict[str, A]:
    x = supports(kind, r, p)
    v = contact(kind, r)
    ids = [0, 1, 2] if kind == 0 else [0, 1, 2, 3]
    c = np.broadcast_to(v[ids], (len(p), len(ids), 4))
    e = supports(kind, r, axes(p, "edge"))
    m = supports(kind, r, axes(p, "mid"))
    return {
        "v": x,
        "vc": np.hstack((x, c)),
        "ve": np.hstack((x, e)),
        "vm": np.hstack((x, m)),
        "vce": np.hstack((x, c, e)),
        "vcm": np.hstack((x, c, m)),
        "vem": np.hstack((x, e, m)),
        "vcem": np.hstack((x, c, e, m)),
    }


def pilot(N: int, seed: int) -> None:
    g = frames(N, seed)
    t0 = time.monotonic()
    for k, r in [(0, 1 / 3), (1, 0.366), (2, 0.366)]:
        data = prep(g, k, r)
        w = score(g, data["v"])
        for key, x in data.items():
            d = test(g, x, r)
            show(f"{k}_{key}", d, w)
            np.savez(WORK / f"{k}_{key}.npz", x=x, p=g, d=d, w=w)
        print(k, "seconds", round(time.monotonic() - t0, 1), flush=True)


if __name__ == "__main__":
    pilot(int(sys.argv[1]), int(sys.argv[2]))
