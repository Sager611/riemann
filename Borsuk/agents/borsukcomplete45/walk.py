"""Continuum proof B: direct product bounds on each plane; walk every edge from the common apex."""

import json
import sys
import time
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
from cross import normal

Vec = tuple[int, ...]
if not __debug__:
    raise RuntimeError("use assertions")


def simple(v: Vec) -> Vec:
    q = gcd(*v)
    assert q > 0
    return tuple(x // q for x in v)


def apex(scores: list[list[int]]) -> Vec:
    # Rows of score differences define the common point by Cramer's rule.
    def det(rows: list[list[int]]) -> int:
        n = len(rows)
        if n == 1:
            return rows[0][0]
        return sum(
            (-1) ** j * v * det([p[:j] + p[j + 1 :] for p in rows[1:]])
            for j, v in enumerate(rows[0])
        )

    def difference(row: list[int]) -> list[int]:
        return [v - u for v, u in zip(row, scores[0], strict=True)]

    D = list(map(difference, scores[1:]))
    v = [(-1) ** j * det([p[:j] + p[j + 1 :] for p in D]) for j in range(5)]
    assert v[-1]
    return simple(tuple(t if v[-1] > 0 else -t for t in v))


def walk(planes: list[Vec], peak: Vec) -> set[Vec]:
    planes = sorted(set(map(simple, planes)))
    pending = {peak}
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
    return {tuple(k * 10**10 // v[4] for k in v[:4]) for v in seen}


def verify(file: Path) -> tuple[int, int]:
    a, b, target, S, sites, groups = json.loads(file.read_text())
    assert type(a) is type(b) is type(target) is int and b > 0
    r = F(a, b)
    assert 0 < r < F(2, 5) and target == 9499
    for data in S + sites:
        assert all(type(u) is int for u in data)
    assert len(S) == len(groups) == 5 and all(len(row) == 5 for row in S)
    assert all(len(p) == 4 for p in sites)
    p = apex(S)
    q = F(sum(j * j for j in p[:4]), p[4] ** 2)
    assert 1 - q - r > 0 and (1 - q - r) ** 2 > 4 * q * r
    top = 0
    total = 0
    for i, group in enumerate(groups):
        # The cube bounds are valid as r<.4<(.64)^2.
        planes = [
            tuple(25 * sgn * (j == k) for k in range(4)) + (-16,)
            for j in range(4)
            for sgn in (-1, 1)
        ]
        for j in range(5):
            if j != i:
                planes.append(tuple(x - y for x, y in zip(S[j], S[i], strict=True)))
        for j, *coeff in group:
            assert len(coeff) == 4 and all(type(x) is int for x in (j, *coeff))
            assert -1 <= j < len(sites)
            centre = [0] * 4 if j == -1 else sites[j]
            n = [F(x, 100000) for x in coeff]
            # n.x <= n.c + (radius²+||n||²)/2.
            upper = sum(v * F(c, 10000000) for v, c in zip(n, centre, strict=True))
            upper += (sum(v * v for v in n) + (r if j == -1 else 1)) / 2
            row = n + [-upper]
            scale = lcm(*(t.denominator for t in row))
            planes.append(tuple(int(t * scale) for t in row))
        vv = walk(planes, p)
        total += len(vv)
        for x, y in combinations(vv, 2):
            d = (x[0] - y[0]) ** 2 + (x[1] - y[1]) ** 2 + (x[2] - y[2]) ** 2 + (x[3] - y[3]) ** 2
            top = max(top, d)
    assert top <= (target * 10**6 - 5) ** 2, (file, top)
    return total, top


if __name__ == "__main__":
    start = time.process_time()
    for path in [ROOT / "cert" / (s + ".json") for s in sys.argv[1:]] or sorted(
        (ROOT / "cert").glob("*.json")
    ):
        n, d = verify(path)
        print(path.stem, n, d, "PASS", flush=True)
    print("CPU", time.process_time() - start)
