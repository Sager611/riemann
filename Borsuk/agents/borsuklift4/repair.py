"""Candidate five-score repairs from free cells. Integer/rational evaluation."""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

import numpy as np
from numpy.typing import NDArray

from exact import ROOT, Vec, Z, decode, scalar, sq

A = NDArray[np.float64]
IntArray = NDArray[np.int64]
S = 10**9
NULL = (Z,) * 4
E = (Z, Z, Z, Q(1))


def add(a: Vec, b: Vec, u: Q = Q(1), v: Q = Q(1)) -> Vec:
    return tuple(u * i + v * j for i, j in zip(a, b, strict=True))


def frames(p: list[Vec], op: str):
    copies = [NULL, *p]
    if op == "slope":
        for rate in [Q(1, 3), Q(1, 5), Q(1), Q(3, 2), Q(2)]:
            for j, sign in product(range(5), (1, -1)):
                yield (
                    [j, sign, rate.numerator, rate.denominator],
                    p + [add(copies[j], E, Q(1), sign * rate)],
                )
    elif op == "split":
        for drop in range(4):
            q = [v for j, v in enumerate(p) if j != drop]
            for f in [NULL, p[drop], *q]:
                yield [drop, copies.index(f)], q + [add(f, E, Q(1), Q(s * 3, 5)) for s in (1, -1)]
    elif op == "merge":
        for i, j in combinations(range(4), 2):
            q = [v for k, v in enumerate(p) if k not in (i, j)]
            q.append(add(p[i], p[j], Q(1, 2), Q(1, 2)))
            for f in [NULL, p[i], p[j]]:
                yield [i, j, copies.index(f)], q + [add(f, E, Q(1), Q(s * 3, 5)) for s in (1, -1)]
    elif op == "edge":
        for i, j in combinations(range(4), 2):
            for sign in (1, -1):
                f = add(p[i], p[j], Q(1, 2), Q(1, 2))
                yield [i, j, sign], p + [add(f, E, Q(1), Q(sign * 3, 5))]
    elif op == "replace":
        for drop in range(4):
            q = [v for j, v in enumerate(p) if j != drop]
            for a, b in product(range(5), repeat=2):
                yield (
                    [drop, a, b],
                    q + [add(copies[k], E, Q(1), Q(s * 3, 5)) for k, s in [(a, 1), (b, -1)]],
                )
    else:
        raise ValueError(op)


def certify(x: list[Vec], w: list[Vec], off: list[int]) -> Q:
    assert len(off) == len(w) == 5
    cells = []
    for v in x:
        scores = [scalar(v, u) + Q(b, S) for u, b in zip(w, off, strict=True)]
        cells.append({i for i, t in enumerate(scores) if t == max(scores)})
    return max(sq(x[i], x[j]) for i, j in combinations(range(len(x)), 2) if cells[i] & cells[j])


def propose(y: A, i: IntArray, j: IntArray) -> list[int] | None:
    d = y[:, :, None] - y[:, None, :]
    G = np.maximum(d[i], d[j])
    for c in range(5):
        G[:, c, c] = -10
    w = np.zeros(5)
    for _ in range(180):
        m = (G + w[None, :, None]).max(1).min(0)
        if (m - w).min() > 1.0e-7:
            return np.rint(w * S).astype(int).tolist()
        if (m - w).max() < -1.0e-6:
            break
        w = (m + w) / 2
        w -= w[0]
    return None


def fit(x: list[Vec], p: list[Vec], op: str, t: Q):
    z = np.array(x, float)
    edges = [
        (i, j)
        for i, j in combinations(range(len(z)), 2)
        if float(np.linalg.norm(z[i] - z[j])) >= float(t) - 1e-10
    ]
    i, j = np.array(edges).T
    for desc, w in frames(p, op):
        off = propose(z @ np.array(w, float).T, i, j)
        if off is not None:
            v = certify(x, w, off)
            if v < t * t:
                return desc, off, isqrt(v.numerator * 10**14 // v.denominator) + 1
    return None


if __name__ == "__main__":
    data = json.loads((ROOT / "tests.json").read_text())
    out = {}
    for name, row in data.items():
        case = decode(row)
        values = {}
        for op in ("slope", "split", "merge", "edge", "replace"):
            values[op] = fit(case.p + case.x, case.p, op, Q(95, 100))
        print(name, *[(v[-1] if v else "-") for v in values.values()], flush=True)
        out[name] = values
    (ROOT / "repair.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
