"""Evaluate prescribed and adaptive rules on each archived sample."""

import json
import sys
from math import isqrt

import numpy as np

from core import DATA, WORK, A, IntArray, M
from fit import optimize
from map import diameters, timing
from rigid import certify
from rules import RULES, encode, fitlinear, integer, linear, vor, voronoi
from sample import Sample, known, read


def fanmatrix(x: IntArray, w: A) -> IntArray:
    for tweak in (0.0, 1.0e-7, -3.0e-7, 1.0e-6, -1.0e-6, 5.0e-6):
        q = w.copy()
        q[:, 4] += tweak * np.arange(5)
        z = np.rint(q * 1.0e8).astype(np.int64)
        try:
            certify(x, z)
        except AssertionError:
            continue
        return z
    raise RuntimeError("fan rounding margin")


def bench(s: Sample) -> None:
    file = RULES / (s.name + ".json")
    if file.exists():
        return
    start = timing()
    x = s.x
    v = voronoi(s)
    w = fitlinear(s.floats, np.array(list(map(int, s.labels)), np.int64))
    raw = integer(w)
    _, z = optimize(s, w, False, 45)
    aff = integer(z)
    _, q = optimize(s, w, True, 55)
    fan = fanmatrix(x, q)
    labels = [vor(x, j) for j in v] + [linear(x, j) for j in (raw, aff, fan)]
    ans = diameters(x, [encode(y) for y in labels])
    row = [v, raw.tolist(), aff.tolist(), fan.tolist(), ans]
    temp = WORK / "scores"
    temp.write_text(json.dumps(row, separators=(",", ":")) + "\n")
    temp.replace(file)
    top = [(isqrt(v[0]) + 1) / M for v in ans]
    print(s.name, top[0], top[1], min(top[2:8]), *top[-3:], round(timing() - start, 3), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    RULES.mkdir(exist_ok=True)
    for path in [DATA / (name + ".gz") for name in sys.argv[1:]] or known():
        bench(read(path))
