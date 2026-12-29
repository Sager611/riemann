"""Second exact replay: ordered-word support check, vertex-edge walk, all relative orders."""

import json
import sys
from fractions import Fraction as R
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
from time import process_time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
import direct
from cross import coordinates, horizontal, normal

Vec = tuple[int, ...]
Rows = list[list[int]]

if not __debug__:
    raise RuntimeError("run with assertions")


def simple(v: Vec) -> Vec:
    q = gcd(*v)
    assert q > 0
    return tuple(x // q for x in v)


def poly(data: Rows, rank: int, part: int, cut: int) -> set[Vec]:
    unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    planes = [v + (-1,) for v in unit] + [tuple(-x for x in v) + (0,) for v in unit[:3]]
    planes.append((0, 0, 0, -2, -1))
    if cut:
        for j in (150, 255, 300, 320, 350, 400):
            lo, hi = 0, 1000001
            while hi - lo > 1:
                u = (lo + hi) // 2
                if u * u + j * j * 500000 <= 10**12:
                    lo = u
                else:
                    hi = u
            planes.append((0, 0, 1000 * j, -2 * lo, lo - 2000000))
    planes.extend(tuple(row[3:]) for row in data[10:])
    p, q, r, level = data[rank + 5]
    planes.append(tuple((1 - 2 * part) * x for x in (p, q, r, -100000000, level)))
    rows = data[9]
    for j in range(0, len(rows), 5):
        h = rows[j]
        assert 0 <= h < 3
        f = data[2 + h]
        y = coordinates(tuple(rows[j + 1 : j + 5]))
        normals = tuple(
            160000 * f[i] + 2000000 * sum(b * d for b, d in zip(coordinates(v), y, strict=True))
            for i, v in enumerate(unit)
        )
        planes.append(normals + (160000 * f[4] - sum(x * x for x in y),))
    planes = sorted(set(map(simple, planes)))
    pending = {simple((0, 0, 0, level, 100000000))}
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
    # Downward rounding costs strictly less than sqrt(5)/10^9 per vertex.
    return {tuple(u * 10**9 // (4 * v[4]) for u in coordinates(v)) for v in seen}


def verify(data: Rows) -> None:
    assert [len(row) for row in data[:9]] == [4, 9, 5, 5, 5, 4, 4, 4, 4]
    assert all(type(z) is int for row in data for z in row)
    assert len(data[9]) % 5 == 0
    s, a, b, target = data[0]
    assert 357000 <= s < 363840 and 0 < target <= 999800
    assert a == 0 and b == 0
    direct.verify(data)
    horizontal(data, R(s, 10**6), R(1))
    top = count = 0
    for part in (0, 1):
        block = []
        for rank in range(4):
            options = (1,) if part == 1 and rank < 3 else (0,)
            v = set().union(*(poly(data, rank, part, j) for j in options))
            block.append(v)
            count += len(v)
        for perm in permutations(range(4)):
            if part and perm[0]:
                continue
            for rank in range(4):
                # perm maps ranks of point one to ranks of point two.
                other = block[perm[rank]]
                for x in block[rank]:
                    a, b, c, d, t = x
                    for y in other:
                        sq = (
                            (a - y[perm[0]]) ** 2
                            + (b - y[perm[1]]) ** 2
                            + (c - y[perm[2]]) ** 2
                            + (d - y[perm[3]]) ** 2
                            + (t - y[4]) ** 2
                        )
                        top = max(top, sq)
    assert top <= (1000 * target - 5) ** 2, top
    print(s, count, "vertices; upper rounded D² numerator", top, "PASS", flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted(ROOT.glob("rule*.json")):
        start = process_time()
        verify(json.loads(Path(f).read_text()))
        print("seconds", round(process_time() - start, 2))
