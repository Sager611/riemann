"""Rational geometry and strict KKM blockers. Standard library only."""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent
S = 10**11
Vec = tuple[Q, ...]
Z = Q()
MODES = list(product(range(5), (1, -1)))
if not __debug__:
    raise RuntimeError("use assertions")


class Case(NamedTuple):
    p: list[Vec]
    x: list[Vec]
    weights: list[Q]
    frames: list[tuple[int, int]]
    incidence: list[list[int]]
    offsets: list[list[int]]


def scalar(a: Vec, b: Vec) -> Q:
    return sum((u * v for u, v in zip(a, b, strict=True)), Z)


def diff(a: Vec, b: Vec) -> Vec:
    return tuple(u - v for u, v in zip(a, b, strict=True))


def sq(a: Vec, b: Vec) -> Q:
    d = diff(a, b)
    return scalar(d, d)


def unit(data: list[int]) -> Vec:
    *q, i, sign = data
    assert 0 <= i <= len(q) and abs(sign) == 1
    v = sum(k * k for k in q)
    out = [2 * S * k for k in q]
    out.insert(i, sign * (S * S - v))
    return tuple(Q(k, S * S + v) for k in out)


def solve(a: list[list[Q]], b: list[Q]) -> list[Q]:
    m = [u + [v] for u, v in zip(a, b, strict=True)]
    assert all(len(u) == len(m) + 1 for u in m)
    for k in range(len(m)):
        j = max(range(k, len(m)), key=lambda t: abs(m[t][k]))
        m[k], m[j] = m[j], m[k]
        m[k] = [v / m[k][k] for v in m[k]]
        for j in range(len(m)):
            if j != k:
                m[j] = [t - m[j][k] * q for t, q in zip(m[j], m[k], strict=True)]
    return [v[-1] for v in m]


def decode(row: list) -> Case:
    R, sites, pairs, modes, ids, w = row
    p = [tuple(Q(R, S) * v for v in unit(z)) + (Z,) for z in sites]
    assert len(p) == 4 and all(len(t) == 4 for t in p)
    lam = solve([list(u) for u in zip(*p, strict=True)][:3] + [[Q(1)] * 4], [Z, Z, Z, Q(1)])
    x = []
    for z in pairs:
        if len(z) == 8:
            x.extend(tuple(Q(v, S) for v in pt) for pt in (z[:4], z[4:]))
        else:
            assert len(z) == 9
            d = unit(z[4:])
            x.extend(
                tuple(Q(a, S) + s * t / 2 for a, t in zip(z[:4], d, strict=True)) for s in (1, -1)
            )
    return Case(p, x, lam, list(map(tuple, modes)), ids, w)


def geometry(case: Case) -> None:
    p, x, lam = case.p, case.x, case.weights
    r = scalar(p[0], p[0])
    assert Q(".31675") < r < Q(".363")
    assert all(scalar(z, z) == r for z in p)
    assert (
        min(lam) > 0
        and sum(lam) == 1
        and all(sum(v * z[j] for v, z in zip(lam, p, strict=True)) == 0 for j in range(4))
    )
    assert all(scalar(z, z) < r for z in x)
    assert all(sq(a, b) <= 1 for a, b in combinations(p + x, 2))


def scores(p: list[Vec], x: list[Vec], mode: tuple[int, int]) -> list[Vec]:
    k, sign = mode
    if -4 <= k < 0 and sign == 0:
        q = [v for j, v in enumerate(p) if j != -k - 1]
        return [tuple(scalar(a, z) for a in q) + (Q(3, 5) * z[3], -Q(3, 5) * z[3]) for z in x]
    assert 0 <= k < 5 and abs(sign) == 1
    return [
        tuple(scalar(a, z) for a in p)
        + ((scalar(p[k - 1], z) if k else Z) + Q(sign * 3, 5) * z[3],)
        for z in x
    ]


def check(case: Case) -> tuple[Q, Q]:
    p, x, _, modes, ids, w = case
    geometry(case)
    assert modes in (MODES, [(0, 1)], [(1, 1)], MODES + [(-i, 0) for i in range(1, 5)])
    margin = Q(5)
    lower = Q(5)
    for frame, indices, bias in zip(modes, ids, w, strict=True):
        assert len(indices) == len(bias) == 5
        a = scores(p, x, frame)
        for i, k in enumerate(indices):
            assert k >= 0 and 2 * k + 1 < len(x)
            lower = min(lower, sq(x[2 * k], x[2 * k + 1]))
            for y in a[2 * k : 2 * k + 2]:
                b = [v + Q(t, S) for v, t in zip(y, bias, strict=True)]
                margin = min(margin, min(b[i] - b[j] for j in range(5) if i != j))
    assert margin > Q(1, 10**8)
    assert lower >= Q(95, 100) ** 2
    return lower, margin


def main():
    data = json.loads((ROOT / "tests.json").read_text())
    for name, row in data.items():
        case = decode(row)
        lower, gap = check(case)
        print(
            name,
            len(case.frames),
            len(case.x) + 4,
            round(float(scalar(case.p[0], case.p[0])), 9),
            round(float(min(case.weights)), 7),
            isqrt(lower.numerator * 10**18 // lower.denominator),
            round(float(gap), 10),
            flush=True,
        )


if __name__ == "__main__":
    main()
