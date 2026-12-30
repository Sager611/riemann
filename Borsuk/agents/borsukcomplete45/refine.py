"""Warm rotations and translations against near-tie pressure."""

import json
from math import isqrt

import numpy as np

from benchmark import fanmatrix
from core import ROOT, WORK, A, IntArray, M
from fit import optimize
from map import diameters, timing
from rigid import certify
from rules import RULES, encode, integer, linear, regular
from sample import Sample, known, read

OUT = ROOT / "refined"


def zero_matrix(x: IntArray, w: A) -> IntArray:
    for tweak in (0.0, 1.0e-7, -3.0e-7, 1.0e-6, -1.0e-6, 5.0e-6, -1.0e-5, 1.0e-4):
        q = w.copy()
        q[:, 4] = 0.0
        q[:, 0] += tweak * np.arange(5)
        z = np.rint(regular(q) * 1.0e8).astype(np.int64)
        try:
            certify(x, z)
        except AssertionError:
            continue
        return z
    raise RuntimeError("zero fan rounding margin")


def fit(s: Sample) -> None:
    file = OUT / (s.name + ".json")
    if file.exists():
        return
    start = timing()
    _, raw, aff, fan, prev = json.loads((RULES / file.name).read_text())
    w = regular(np.array(fan, dtype=float) * 1.0e-8)
    a = np.array(aff, dtype=float)
    a /= np.linalg.norm(a[:, :4], axis=1).mean()
    z = regular(np.array(raw, dtype=float) * 1.0e-7)
    _, b = optimize(s, a, False, 40, 0.908, rate=0.020)
    _, q = optimize(s, w, True, 48, 0.912, rate=0.021)
    _, u = optimize(s, z, True, 48, 0.928, zero=True, rate=0.058)
    scores = [integer(b), fanmatrix(s.x, q), zero_matrix(s.x, u)]
    labels = [encode(linear(s.x, j)) for j in scores]
    values = diameters(s.x, labels)
    for i, rec in enumerate([aff, fan]):
        if values[i][0] > prev[i + 9][0]:
            scores[i] = np.array(rec)
            values[i] = prev[i + 9]
    payload = [[w.tolist() for w in scores], values]
    tmp = WORK / "refine"
    tmp.write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    tmp.replace(file)
    print(s.name, *[(isqrt(r[0]) + 1) / M for r in values], round(timing() - start, 3), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    OUT.mkdir(exist_ok=True)
    for path in known():
        fit(read(path))
