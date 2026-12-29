"""Coupled-plane inequalities: rational binomial and exact square completion."""

import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "borsukfive4"))
import check as old

Vec = tuple[int, ...]
Rows = list[list[int]]
U = 10**8
M = 10**6


def verify(c: Rows, s: Q, table: list[tuple[int, list[Vec], Vec]]) -> None:
    if len(c) == 10:
        return
    D = Q(3, 8) - s
    mass = 16 * D / (1 - 8 * D)
    cs = []
    cf = Q(1)
    rem = 1 - old.root(1 - mass, False)
    inv = 1 / old.root(1 - mass, False)
    for i in range(1, 7):
        cf *= Q(3 - 2 * i, 2 * i)
        cs.append(cf * (mass / 4) ** i / 48)
        rem -= abs(cf) * mass**i
        inv -= 2 * i * abs(cf) * mass ** (i - 1)
    ds = [(-1) ** (i + 1) * (mass / 4) ** i / 8 for i in range(1, 7)]
    shift = D + mass**7 / (32 * (1 - mass))

    def p(k: int, j: int) -> Q:
        tail = old.root(Q(j * (4 - j), 4)) * (old.root(Q(1, k) - Q(1, 4)) * rem + inv * mass / 4)
        return Q(max(k + j - 4, 0), k) - Q(j, 4) + tail

    upper = [p(k, j) for k in range(1, 4) for j in range(1, 4)]
    for count, rows, v in table:
        values = []
        for base, y in zip(upper, rows, strict=True):
            z = base + sum(a * b for a, b in zip(cs, y, strict=True)) / count
            values.append(-z * old.root(Q(2), z > 0))
        cost = sum(a * b for a, b in zip(ds, v, strict=True)) / count - shift
        for row in c[10:]:
            base, weight, price, *plane = row
            assert base in (1, 2) and 0 <= weight <= U and price >= 0 and len(plane) == 5
            w = Q(weight, U)
            f = [w * values[j] + (1 - w) * values[base * 3 + j] for j in range(3)]
            u, vv, y = (a - Q(b, U) for a, b in zip(f, plane[:3], strict=True))
            norm = u * u + (vv - u) ** 2 + (y - vv) ** 2 + y * y + Q(plane[3], U) ** 2
            assert Q(plane[4], U) <= s - 1 + Q(price, U) * cost - norm / 4


def circle() -> list[Vec]:
    ans = []
    for b in (150000, 255000, 300000, 320000, 350000, 400000):
        u = isqrt(M * M - b * b // 2)
        assert 2 * u * u + b * b <= 2 * M * M
        ans.append((0, 0, b, -2 * u, u - 2 * M))
    return ans
