"""Independent exact reconstruction by stereographic formulas and cycle sums."""

import json
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**11
Vec = tuple[Q, ...]
Z = Q()
if not __debug__:
    raise RuntimeError("use assertions")


def normal(data: list[int]) -> Vec:
    *a, j, s = data
    assert len(a) <= 3 and 0 <= j <= len(a) and abs(s) == 1
    t = [Q(k, S) for k in a]
    r = sum(k * k for k in t)
    v = [2 * z / (1 + r) for z in t]
    v.insert(j, s * (1 - r) / (1 + r))
    return tuple(v)


def dot(a: Vec, b: Vec) -> Q:
    return sum((x * y for x, y in zip(a, b, strict=True)), Z)


def det(u: list[list[Q]]) -> Q:
    if len(u) == 1:
        return u[0][0]
    return sum(
        (
            (-1) ** i * v * det([row[:i] + row[i + 1 :] for row in u[1:]])
            for i, v in enumerate(u[0])
        ),
        Z,
    )


def decode(row: list) -> tuple[list[Vec], list[Vec]]:
    R, sites, pairs, *_ = row
    p = [tuple(Q(R, S) * t for t in normal(z)) + (Z,) for z in sites]
    assert len(p) == 4 and all(len(v) == 4 and v[3] == 0 for v in p)
    m = [list(v[:3]) + [Q(1)] for v in p]
    assert all(
        (-1) ** (3 + i) * det([u[:3] for j, u in enumerate(m) if i != j]) * det(m) > 0
        for i in range(4)
    )
    x = []
    for z in pairs:
        assert len(z) in (8, 9)
        if len(z) == 8:
            x.extend(tuple(Q(t, S) for t in v) for v in [z[:4], z[4:]])
        else:
            c = tuple(Q(t, S) for t in z[:4])
            v = normal(z[4:])
            x.extend(
                tuple(a + t * b for a, b in zip(c, v, strict=True)) for t in [Q(1, 2), Q(-1, 2)]
            )
    r = Q(R, S) ** 2
    assert Q(1267, 4000) < r < Q(363, 1000) and all(dot(z, z) == r for z in p)
    assert all(dot(z, z) < r for z in x)
    assert all(dot(a, a) + dot(b, b) - 2 * dot(a, b) <= 1 for a, b in combinations(p + x, 2))
    return p, x


def cycles():
    for k in range(2, 6):
        for c in permutations(range(5), k):
            if c[0] == min(c):
                yield c


def check(row: list, first: int = 0) -> tuple[int, int]:
    p, x = decode(row)
    modes, ids = row[3:5]
    original = [list(k) for k in product(range(5), (1, -1))]
    assert modes in ([[0, 1]], [[1, 1]], original, original + [[-i, 0] for i in range(1, 5)])
    lower = Q(1)
    count = 0
    shortest = 6
    negative = 6
    for (q, s), group in zip(modes, ids, strict=True):
        assert len(group) == 5
        if q < 0:
            v = p[: (-q - 1)] + p[-q:] + [(Z, Z, Z, Q(k, 5)) for k in (3, -3)]
        else:
            a = p[q - 1] if q else (Z,) * 4
            v = p + [a[:3] + (Q(3 * s, 5),)]
        cost = []
        for i, k in enumerate(group):
            assert 0 <= 2 * k < len(x)
            u, w = x[2 * k : 2 * k + 2]
            lower = min(lower, dot(u, u) + dot(w, w) - 2 * dot(u, w))
            cost.append([min(dot(t, v[i]) - dot(t, b) for t in [u, w]) for b in v])
        for c in cycles():
            gain = sum(cost[i][j] for i, j in zip(c, c[1:] + c[:1], strict=True))
            if gain <= 0:
                shortest = min(shortest, len(c))
            if gain < 0:
                negative = min(negative, len(c))
            assert gain > 0 or first > 0
            count += 1
    assert lower >= Q(19, 20) ** 2
    if first:
        assert negative == shortest == first
    return count, isqrt(lower.numerator * 10**18 // lower.denominator)


if __name__ == "__main__":
    total = 0
    for name, row in json.loads((ROOT / "tests.json").read_text()).items():
        n, m = check(row)
        print(name, n, m, flush=True)
        total += n
    print("total", total)
    for k, row in json.loads((ROOT / "cycle.json").read_text()).items():
        print("shortest", k, check(row, int(k)))
