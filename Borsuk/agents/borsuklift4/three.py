"""Evaluate the three-contact version of the split-normal rule using the arc4 inputs."""

import gzip
import json
import os
import subprocess as sp
import sys
from fractions import Fraction as Q
from itertools import product
from math import isqrt

import numpy as np

from exact import ROOT
from repair import IntArray, propose

ARC = ROOT.parent / "borsukarc4"
sys.path.insert(0, str(ARC))
from core import cases
from verify import SQ, check_grid, trig

S = 10**8
L = 10**8
G = 10**9
OUT = ROOT / "three"
PAIR = [(a, b) for a, b in product(range(4), repeat=2)]
ANGLE = list(range(0, 180, 15))


def normals(t: int, h: int, i: int, j: int) -> IntArray:
    # diameter sqrt(3) convention. Physical slopes .6 -> .6 sqrt(3) normals
    p = [(Q(0), Q(0)), (Q(1), Q(0)), (Q(-1, 2), SQ / 2), (Q(-1, 2), -SQ / 2)]
    v = [(a, b, Q(), Q()) for a, b in p[1:]]
    for k, theta in ((i, t), (j, t + h)):
        u, b = trig(theta)
        v.append((*p[k], Q(3, 5) * SQ * u, Q(3, 5) * SQ * b))
    z = np.array([[round(a * L) for a in row] for row in v], np.int64)
    assert np.abs(z).max() <= 110000000
    return z


def read(stem: str) -> tuple[IntArray, int]:
    lines = gzip.decompress((ARC / "data" / (stem + ".gz")).read_bytes()).splitlines()
    pts = [tuple(map(int, row.split())) for row in lines]
    assert len(pts) == 16384 and all(len(p) == 4 and max(map(abs, p)) <= S for p in pts)
    return np.array(pts, np.int64), check_grid(stem.split("-")[0], pts)


def masks(x: IntArray, n: IntArray, w: list[int]) -> IntArray:
    b = np.array(w, np.int64)
    assert len(w) == 5 and max(map(abs, w)) < 10 * G
    y = x @ n.T + (S * L // G) * b
    return (y >= y.max(1)[:, None] - 25 * S) @ np.array([1, 2, 4, 8, 16], np.int64)


def candidate(x: IntArray, t: int, models: list[tuple[int, int, int, int]]):
    z = x / S
    a = z @ z.T
    i, j = np.where(
        np.triu(np.diag(a)[:, None] + np.diag(a) - 2 * a, 1) > 3 * (t / 10000) ** 2 - 1.0e-6
    )
    for desc in models:
        v = normals(*desc)
        y = z @ (v / L).T
        w = propose(y, i, j)
        if w is not None:
            return desc, w
    return None


def eval_mask(x: IntArray, sets: list[IntArray]) -> list[int]:
    raw = f"{len(x)}\n" + " ".join(map(str, x.ravel())) + "\n"
    raw += "".join(" ".join(map(str, s)) + "\n" for s in sets)
    res = sp.run([ROOT / "width"], input=raw, capture_output=True, check=True, text=True)
    return [isqrt((int(q) + 20 * S) // 3) + 1 for q in res.stdout.splitlines()]


def fit(name: str) -> None:
    x, k = read(name + "-191")
    payload = []
    for angles in [[180], [120, 90, 135, 150, 60]]:
        ms = [(t, h, i, j) for h in angles for i, j in PAIR for t in ANGLE]
        for target in [9500, 9700, 9900, 9999, 10000]:
            result = candidate(x[:k], target, ms)
            if result:
                break
        print(name, k, angles, target, result, flush=True)
        if result:
            desc, w = result
            n = normals(*desc)
            payload.append([desc, w, eval_mask(x[:k], [masks(x[:k], n, w)])[0]])
    (OUT / (name + ".json")).write_text(json.dumps(payload, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    os.chdir(ARC)
    OUT.mkdir(exist_ok=True)
    for name in cases():
        fit(name)
