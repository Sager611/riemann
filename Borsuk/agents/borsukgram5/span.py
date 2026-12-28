"""Resumable exact support proof on the full ten-dimensional cube.
Usage: python span.py --run to regenerate; python span.py for verification.
"""

import json
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt

from points import ROOT

# isort: split
from cells import clip
from regular import x as ordered

if not __debug__:
    raise RuntimeError("run with assertions")

D = F(845, 1000)
L, U = F(560, 1000), F(781, 1000)
E = (U - L) ** 2 / (8 * (U + L))
BETA = F(3, 4)
Vec = tuple[int, ...]
Rows = tuple[Vec, Vec, int]
BASIS: list[Rows] = [
    ((4, -1, -1, -1, -1), (0, 1, 1, 1, 1), 826),
    ((3, 3, -2, -2, -2), (0, 0, 1, 1, 1), 847),
    ((2, 2, 2, -3, -3), (0, 0, 0, 1, 1), 888),
    ((1, 1, 1, 1, -4), (0, 0, 0, 0, 1), 1000),
    ((400, 400, 145, -145, -800), (0, 0, 0, 57, 943), 977),
    ((365, 365, 365, -508, -587), (0, 0, 0, 452, 548), 889),
]
S = 10**7


def up(z: F) -> F:
    k = 10**14
    assert z >= 0
    return F(1 + isqrt(int(k * k * z)), k)


def bound(row: Rows) -> int:
    n, a, raw = row
    assert len(n) == len(a) == 5 and sum(n) == 0 and min(a) >= 0 and raw > 0
    t = F(raw, 1000)
    w = [F(v, sum(a)) for v in a]
    v = [b - F(1, 5) for b in w]
    size = up(F(sum(y * y for y in n)))
    upper = (L * U / (L + U) + E) * sum(b * y for b, y in zip(v, n, strict=True))
    upper += size * (E * up(sum((z * z for z in v), F())) + (1 + t * t) / (2 * t))
    for j in range(5):
        for i in range(j):
            c = -(v[i] * n[j] + v[j] * n[i]) / (2 * (L + U))
            c -= BETA * (n[i] + n[j]) / 10
            c -= size * w[i] * w[j] / (2 * t)
            upper += max(c, D * c)
    return -((-upper * S) // 1)


def verify(rows: list[tuple[Rows, int]]) -> None:
    assert D / 2 - (1 - D) * F(7, 10) >= L * L and D / 2 + (1 - D) * F(6, 5) <= U * U
    assert rows[3][0][0] == (1, 1, 1, 1, -4) and rows[3][1] < 4 * S
    h = {(0, 0, 0, 0, 1): 15}
    for i in range(4):
        h[tuple(400000 * int(j == i) for j in range(4)) + (1,)] = 31 ^ (1 << i)
    for k, (row, cap) in enumerate(rows, 5):
        assert cap >= bound(row)
        n = row[0]
        plane = tuple((S // 100000) * sum(n[:j]) for j in range(1, 5)) + (-cap,)
        h = clip(h, plane, k)
    pts = list(map(ordered, h))
    top = F(0)
    for a, b in product(pts, repeat=2):
        top = max(top, sum((y - z) ** 2 for y, z in zip(a, (b[0], *b[:0:-1]), strict=True)))
    print("caps", [v for _, v in rows], len(h), "vertices; max D²", round(float(top), 10))
    assert top <= F(9999, 10000) ** 2
    print("PASS: all ten squared distances independently in [0.845,1]")


def main(run: bool) -> None:
    out = ROOT / "supports"
    if run:
        out.mkdir(exist_ok=True)
    data = []
    for i, row in enumerate(BASIS):
        file = out / f"{i}.json"
        if run and not file.exists():
            tmp = file.with_suffix(".tmp")
            tmp.write_text(json.dumps([row, bound(row)], separators=(",", ":")) + "\n")
            tmp.replace(file)
        raw, cap = json.loads(file.read_text())
        assert raw == json.loads(json.dumps(row)) and type(cap) is int
        data.append((row, cap))
    verify(data)


if __name__ == "__main__":
    main("--run" in sys.argv)
