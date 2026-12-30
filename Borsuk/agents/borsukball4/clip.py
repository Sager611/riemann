"""Exact lower support by uniform quadratic curvature, integer clipping."""

import json
import sys
from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
import check as geom

Vec = tuple[int, ...]
M = 10**7
TARGET = Q(".9998")
if not __debug__:
    raise RuntimeError("use assertions")


def plane(row: list[int], d: Q, e: Q) -> Vec:
    k, p, q, r, h = row
    assert k in (0, 1)
    x, y, z, t = [Q(v, M) for v in (p, q, r, h)]
    base = (1 - x - 2 * y - 3 * z) / 4
    m = [base + x + y + z, base + y + z, base + z, base - k]
    n = sum(v * v for v in m)
    s = sum(m)
    norm = d * (n - s * s) / 2 + t * t - k
    norm -= e * (sum(map(abs, m)) ** 2 - n) / 2
    norm -= 9 * e * e * n / (2 * (d - 3 * e))
    u, v, w = [d * (sum(m[:i]) - i * s / 4) for i in (1, 2, 3)]
    result = [u, v, w, 2 * t, norm - x * u - y * v - z * w - 2 * t * t]
    scale = lcm(*(a.denominator for a in result))
    return tuple(int(scale * a) for a in result)


def corners(t: list[int], k: int, planes: list[Vec]) -> list[Vec]:
    v = {}
    for bits in product([0, 1], repeat=4):
        b = tuple(j * 4 for j in bits[:3]) + (3 * bits[3] - 2, 2)
        v[geom.point(b)] = sum(1 << (2 * i + q) for i, q in enumerate(bits))
    rule = tuple((1 - 2 * k) * val for val in [-t[0], -t[1], -t[2], M, -t[3]])
    for idx, cut in enumerate(dict.fromkeys([rule, *planes]), 8):
        v = geom.clip(v, cut, 1 << idx)
        assert len(v) < 1200
    return [
        (3 * x + 2 * y + z, -x + 2 * y + z, -x - 2 * y + z, -x - 2 * y - 3 * z, 4 * h, 4 * w)
        for x, y, z, h, w in v
    ]


def verify(data: tuple[int, int, list[int], list[list[int]]]) -> None:
    a, b, t, rows = data
    assert type(a) is type(b) is int and len(t) == 4 and all(type(v) is int for v in t)
    assert all(type(v) is int for row in rows for v in row)
    d, e = Q(a, M), Q(b, M)
    assert e >= 0 and d - 3 * e >= Q(9, 10) and d + e <= 1
    cuts = [plane(row, d, e) for row in rows]
    mx = Q()
    sizes = []
    for k in (0, 1):
        vv = corners(t, k, cuts)
        sizes.append(len(vv))
        for x in vv:
            y = x[:k] + x[k:4][::-1]
            for z in vv:
                diff = [p * z[5] - q * x[5] for p, q in zip(y, z[:4], strict=True)]
                h = sum(v * v for v in diff)
                val = (
                    (a - b) * h
                    + b * sum(map(abs, diff)) ** 2
                    + 2 * M * (x[4] * z[5] - z[4] * x[5]) ** 2
                )
                den = 2 * M * (x[5] * z[5]) ** 2
                if val * mx.denominator > den * mx.numerator:
                    mx = Q(val, den)
    assert mx <= TARGET**2, float(mx)
    print(a, b, sizes, round(float(mx), 10), "PASS", flush=True)


if __name__ == "__main__":
    for file in sys.argv[1:] or sorted(ROOT.glob("tile-*.json")):
        verify(json.loads(Path(file).read_text()))
