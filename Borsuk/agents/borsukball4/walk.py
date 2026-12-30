"""Second exact replay: independent uniform support check, vertex-edge walk, reverse free order."""

import json
import sys
from itertools import combinations
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
from cross import coordinates, normal

Vec = tuple[int, ...]
Rows = list[list[int]]

if not __debug__:
    raise RuntimeError("run with assertions")


def simple(v: Vec) -> Vec:
    q = gcd(*v)
    assert q > 0
    return tuple(x // q for x in v)


M = 10000000


def tangent(row: Vec, d: int, w: int) -> Vec:
    k = row[0]
    assert k in (0, 1)
    x = list(coordinates(row[1:]))
    for j in range(4):
        x[j] += M
    x[3] -= 4 * M * k
    n = sum(v * v for v in x[:4])
    total = sum(x[:4])
    skew = sum(abs(x[i] * x[j]) for i, j in combinations(range(4), 2))
    # Multiply the tangent by 32 M³(d−3w). x = 4M times the argument.
    g = d - 3 * w
    coeff = []
    for j in (1, 2, 3):
        coeff.append(2 * M * d * g * (4 * sum(x[:j]) - j * total))
    coeff.append(16 * M * M * g * x[4])
    val = (
        g * (d * (n - total**2) + 2 * M * x[4] ** 2 - 32 * k * M**3 - 2 * w * skew) - 9 * w * w * n
    )
    val -= sum(a * b for a, b in zip(row[1:], coeff, strict=True)) // M
    return simple((*coeff, val))


def poly(part: int, t: list[int], cuts: list[Vec]) -> set[Vec]:
    p, q, r, level = t
    planes = [tuple(-int(i == j) for i in range(4)) + (0,) for j in (0, 1, 2)]
    planes.extend(tuple(int(i == j) for i in range(4)) + (-2,) for j in (0, 1, 2))
    planes.extend([(0, 0, 0, 2, -1), (0, 0, 0, -1, -1)])
    planes.append(tuple((1 - 2 * part) * y for y in (-p, -q, -r, M, -level)))
    planes.extend(cuts)
    planes = sorted(set(map(simple, planes)))
    pending = {simple((0, 0, 0, level, M))}
    seen: set[Vec] = set()
    while pending:
        pt = pending.pop()
        seen.add(pt)
        x, y, z, t, h = pt
        assert h > 0
        values = [-(a * x + b * y + c * z + d * t + e * h) for a, b, c, d, e in planes]
        assert min(values) >= 0
        tight = [p for p, v in zip(planes, values, strict=True) if not v]
        assert len(tight) >= 4
        for triple in combinations(tight, 3):
            i, j, k, dt = normal(*triple)
            if not (i or j or k or dt):
                continue
            orient = {
                1 if w > 0 else -1
                for u, v, r, s, _ in tight
                if (w := i * u + j * v + k * r + dt * s)
            }
            if len(orient) != 1:
                continue
            sign = -orient.pop()
            u, v, r, s = sign * i, sign * j, sign * k, sign * dt
            num, den = 1, 0
            for (A, B, C, D, _), slack in zip(planes, values, strict=True):
                rate = A * u + B * v + C * r + D * s
                if rate * num > den * slack:
                    num, den = slack, rate
            assert den > 0 and num > 0
            nxt = simple(
                (
                    den * x + u * num,
                    den * y + v * num,
                    den * z + r * num,
                    den * t + s * num,
                    den * h,
                ),
            )
            if nxt not in seen:
                pending.add(nxt)
    return {tuple(u * 10**10 // (4 * v[4]) for u in coordinates(v)) for v in seen}


def verify(data: tuple[int, int, list[int], Rows]) -> None:
    d, w, t, rows = data
    assert type(d) is type(w) is int and all(type(x) is int for row in [t, *rows] for x in row)
    assert w >= 0 and 10 * (d - 3 * w) >= 9 * M and d + w <= M
    cuts = [tangent(tuple(line), d, w) for line in rows]
    top = 0
    sizes = []
    for part in (0, 1):
        vv = poly(part, t, cuts)
        sizes.append(len(vv))
        # Reversed sorted free coordinates, plus vertical separation.
        for x in vv:
            for y in vv:
                order = (0, 3, 2, 1) if part else (3, 2, 1, 0)
                u = [x[j] - y[order[j]] for j in range(4)]
                val = 2 * M * (x[4] - y[4]) ** 2
                for a, b in combinations(u, 2):
                    val -= 2 * a * b * (d - w if a * b >= 0 else d + w)
                top = max(top, val)
    assert top <= 2 * M * (9998000000 - 6) ** 2, top
    print(d, w, sizes, "PASS", flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:] or sorted(ROOT.glob("tile-*.json")):
        verify(json.loads(Path(name).read_text()))
