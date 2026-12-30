"""Rational four-contact test families and checks. Squared radii throughout."""

import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from contact import inv, mul, transpose

IntArray = NDArray[np.int64]
A = NDArray[np.float64]
M = 10**7
F = 10**13
RS = [".32", ".33", ".34", ".35", ".357"]
KINDS = ["regular", "one", "two", "adjacent", "star", "light"]
EDGES = list(combinations(range(4), 2))
Rat = list[list[Q]]


def shape(edges: list[Q]) -> tuple[Q, list[Q]]:
    d = [[Q(int(i == j)) for j in range(4)] for i in range(4)]
    for (i, j), q in zip(EDGES, edges, strict=True):
        d[i][j] = d[j][i] = 1 - q
    v = inv(d, positive=True)
    b = list(map(sum, v))
    assert min(b) > 0
    return (1 - 1 / sum(b)) / 2, [z / sum(b) for z in b]


@lru_cache(maxsize=64)
def family(raw: str, kind: str) -> tuple[Rat, list[Q], list[Q]]:
    r = Q(raw)
    if kind == "light":
        # Near-lightest negative pole, asymmetric isosceles ring.
        w = Q(1, 50)
        if r > Q(1, 3):
            from math import isqrt

            f = 1 - 1 / (3 * r)
            w = Q(isqrt(10**12 * f.numerator // f.denominator) + 1, 10**6) + Q(1, 100)
        rr = r * (1 - w * w)
        c = min(Q(55, 100), 1 / (2 * rr) - 1)
        d = [2 * r * (1 + w)] * 3 + [2 * rr * (1 + c)] * 2 + [4 * rr * (1 - c * c)]
        a = [w / (1 + w), c / ((1 + c) * (1 + w))] + [1 / (2 * (1 + c) * (1 + w))] * 2
    else:
        mask = {"regular": [], "one": [0], "two": [0, 5], "adjacent": [0, 1], "star": [0, 1, 2]}[
            kind
        ]
        if kind == "regular":
            b = Q()
        elif kind == "two":
            b = 3 - 8 * r
        elif kind == "one":
            b = min(Q(4, 5), 16 * (Q(3, 8) - r) / (1 - 8 * (Q(3, 8) - r)))
        else:
            # At equal incident deficits >1/3 the low site can lose positivity.
            hi = Q(499, 1000) if kind == "adjacent" else Q(333, 1000)
            lo = Q()
            for _ in range(32):
                mid = (lo + hi) / 2
                y, _ = shape([1 - mid * int(k in mask) for k in range(6)])
                if y >= r:
                    lo = mid
                else:
                    hi = mid
            b = lo
        ds = [1 - b * int(k in mask) for k in range(6)]
        s, a = shape(ds)
        d = [z * r / s for z in ds]
    assert min(a) > 0 and sum(a) == 1 and max(d) <= 1 and min(d) > 0
    g = [[r] * 4 for _ in range(4)]
    for q, (i, j) in zip(d, EDGES, strict=True):
        g[i][j] = g[j][i] = r - q / 2
    assert all(sum(x * y for x, y in zip(row, a, strict=True)) == 0 for row in g)
    inv([row[:3] for row in g[:3]], positive=True)
    return g, d, a


def sites(raw: str, kind: str) -> A:
    g, _, _ = family(raw, kind)
    eigen, U = np.linalg.eigh(np.array(g, float))
    return np.c_[U[:, 1:] * np.sqrt(eigen[1:]), np.zeros(4)]


def check(raw: str, kind: str, basis: list[list[int]], x: IntArray) -> None:
    g, _, a = family(raw, kind)
    y = [[Q(b, F) for b in row] for row in basis]
    assert len(y) == 4 and all(len(row) == 3 and sum(q * q for q in row) < 1 for row in y)
    h = inv(y[:3])
    gram = mul(mul(h, [q[:3] for q in g[:3]]), transpose(h))
    assert max(
        sum(abs(v - int(i == j)) for j, v in enumerate(row)) for i, row in enumerate(gram)
    ) < Q(1, 10**9)
    z = mul([[-v / a[3] for v in a[:3]]], y[:3])[0]
    assert sum(abs(v - w) for v, w in zip(z, y[3], strict=True)) < Q(1, 10**9)
    assert x.dtype == np.int64 and x.shape[1] == 4 and x.min() > -M and x.max() < M
    assert int(np.max(np.sum(x * x, axis=1))) <= Q(raw) * M * M
    assert x[:, 3].max() <= M // 2
    for row in basis:
        vec = np.array([v // 10000 for v in row] + [0], np.int64)
        diff = 100 * x - vec
        assert diff.min() > -1300000000 and diff.max() < 1300000000
        assert int((diff * diff).sum(1).max()) <= (10**9 - 6) ** 2


if __name__ == "__main__":
    for raw in RS:
        for kind in KINDS:
            g, d, a = family(raw, kind)
            print(
                raw, kind, round(float(min(d)), 6), round(float(max(d)), 6), round(float(min(a)), 6)
            )
