"""Exact rational replay, enclosing only square roots in the contacts."""
from __future__ import annotations

import json
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import combinations
from math import isqrt
from pathlib import Path
from sys import argv

Vec = tuple[Q, ...]
I = tuple[Q, Q]
T, G = Q(".9999"), Q(".37")
S = 10**30


def root(x: Q) -> I:
    a = isqrt(x.numerator * S*S // x.denominator)
    return Q(a, S), Q(a + 1, S)


def times(x: Q, i: I) -> I:
    a, b = x * i[0], x * i[1]
    return (a, b) if a <= b else (b, a)


def dot(a: Vec, b: Vec) -> Q:
    return sum((x*y for x, y in zip(a, b)), Q(0))


def d2(a: Vec, b: Vec) -> Q:
    return sum(((x-y)**2 for x, y in zip(a, b)), Q(0))


def contacts(shape: str) -> tuple[Q, tuple[tuple[I, I], ...]]:
    assert shape in ("third", "extreme", "equilateral")
    r = Q(1, 3) if shape == "third" else Q(".322")
    b = 1 - 1/(2*r) if shape == "extreme" else -Q(1, 2)
    assert -1 < b < 0 and 2*r*(1-b) <= 1 and 4*r*(1-b*b) <= 1
    x, y = times(b, root(r)), root(r*(1-b*b))
    return r, ((root(r), (Q(0), Q(0))), (x, y), (x, times(Q(-1), y)))


def det(a: Vec, b: Vec) -> Q:
    return a[0]*b[1] - a[1]*b[0]


def half(v: Vec) -> bool:
    return v[1] < 0 or (v[1] == 0 and v[0] < 0)


def compare(a: Vec, b: Vec) -> int:
    if half(a) != half(b):
        return 1 if half(a) else -1
    d = det(a, b)
    return -1 if d > 0 else int(d < 0)


def replay(shape: str, n: int, p: list[Vec], name: str) -> None:
    assert len(p) == 4*n and all(len(x) == 4 for x in p)
    r, c = contacts(shape)
    check = {
        "diameter²": min(1-d2(x, y) for x, y in combinations(p, 2)),
        "ball²": min(r-dot(x, x) for x in p),
        "heights²": min(abs(dot(x[2:], x[2:])-G*G) for x in p),
        "long²": min(d2(p[i], p[n+3*i+j])-T*T for i in range(n) for j in range(3)),
    }
    assert all((dot(x[2:], x[2:]) > G*G) == (i < n) for i, x in enumerate(p))
    contact, owner = [], []
    for i, x in enumerate(p):
        terms = [(times(x[0], a), times(x[1], b)) for a, b in c]
        intervals = [(u[0]+v[0], u[1]+v[1]) for u, v in terms]
        contact.extend(1 - dot(x, x) - r + 2*a for a, _ in intervals)
        if i >= n:
            j = (i - n) % 3
            owner.extend(intervals[j][0] - b for k, (_, b) in enumerate(intervals) if j != k)
    check.update(contact2=min(contact), owner=min(owner))
    assert min(check.values()) > 0, check
    order = sorted((x[2:] for x in p[:n]), key=cmp_to_key(compare))
    adjacent = list(zip(order, order[1:] + order[:1]))
    spread = n >= 3 and all(det(a, b) > 0 for a, b in adjacent)
    acute = spread and all(dot(a, b) > 0 for a, b in adjacent)
    clique = n >= 2 and min(d2(a, b) for a, b in combinations(p[:n], 2)) > T*T
    assert n < 5 or acute, name
    assert not name.startswith("supplied") or (spread and clique), name
    least = ", ".join(f"{key}={float(val):.8g}" for key, val in check.items())
    print(f"{name}: {least}; max gap <180°: {spread}, <90°: {acute}, long clique: {clique}")


def supplied() -> list[Vec]:
    r = root(Q(1, 3))[0]
    t = root(Q(3, 16))[0]
    h: list[Vec] = [(r, Q(0)), (-r/2, Q(1, 2)), (-r/2, -Q(1, 2))]
    c: list[Vec] = [(Q(1, 2), Q(0)), (-Q(1, 4), t), (-Q(1, 4), -t)]
    allp = [(Q(0), Q(0), a, b) for a, b in h]
    allp += [(x, y, -a/2, -b/2) for a, b in h for x, y in c]
    scale = Q(".99999")
    return [tuple(scale*v for v in x) for x in allp]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O: assertions enforce the checks.")
    replay("third", 3, supplied(), "supplied 0/120/240 scaled")
    for f in argv[1:]:
        data = json.loads(Path(f).read_text(), parse_float=Q, parse_int=int)
        shape, n = data["shape"], data["n"]
        p = [tuple(map(Q, x)) for x in data["points"]]
        replay(shape, n, p, Path(f).stem)
        if shape == "equilateral" and n == 8:
            core = [0, 2, 3, 5, 7]
            for k, extra in enumerate(([], [1], [1, 4]), 5):
                take = sorted(core + extra)
                q = [p[i] for i in take] + [p[n+3*i+j] for i in take for j in range(3)]
                replay(shape, k, q, f"equilateral-{k} from eight")
