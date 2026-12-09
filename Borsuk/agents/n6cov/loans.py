#!/usr/bin/env python3
"""Exact aligned-frame geometry and deletion-minimal loan cores."""
from fractions import Fraction as F
from itertools import combinations, product
from sys import argv
from typing import NamedTuple

from hubs import H, rotate


class Q(NamedTuple):
    a: F
    b: F = F(0)  # a+b sqrt(2)

    def __add__(self, g: "Q") -> "Q":
        return Q(self.a+g.a, self.b+g.b)

    def __sub__(self, g: "Q") -> "Q":
        return Q(self.a-g.a, self.b-g.b)

    def __mul__(self, g: "Q") -> "Q":
        return Q(self.a*g.a+2*self.b*g.b, self.a*g.b+self.b*g.a)

    def sign(self) -> int:
        a, b = self
        if a == 0:
            return (b > 0)-(b < 0)
        if b == 0 or (a > 0) == (b > 0):
            return (a > 0)-(a < 0)
        gap = a*a-2*b*b
        return ((gap > 0)-(gap < 0))*((a > 0)-(a < 0))


type Vec = tuple[Q, ...]


class Point(NamedTuple):
    name: str
    axial: Vec
    trans: Vec


ZERO = Q(F(0))
ONE = Q(F(1))
UNIF = (Q(F(1, 4)),)*4
VERTS: tuple[Vec, ...] = tuple(tuple(Q(F(i == j)) for j in range(4)) for i in range(4))
CORE: tuple[tuple[str, str], ...] = (("m23", "m12"), ("m23", "m02"), ("m01", "m03"), ("m01", "m02"))


def require(test: bool, msg: str) -> None:
    if not test:
        raise ValueError(msg)


def dot(v: Vec, w: Vec) -> Q:
    acc = ZERO
    for x, y in zip(v, w, strict=True):
        acc = acc+x*y
    return acc


def dist(x: Point, y: Point) -> Q:
    return Q(F(5, 4))-dot(x.axial, y.axial)-dot(x.trans, y.trans)


def winners(v: Vec) -> set[int]:
    return {i for i, q in enumerate(v) if all((q-r).sign() >= 0 for r in v)}


def points(mutate: bool) -> dict[str, Point]:
    ps = {f"p{i}": Point(f"p{i}", v, UNIF) for i, v in enumerate(VERTS)}
    ps.update({f"q{i}": Point(f"q{i}", UNIF, v) for i, v in enumerate(VERTS)})
    u, v = Q(F(1, 2), F(1, 4)), Q(F(1, 2), F(-1, 4))
    for i, j in combinations(range(4), 2):
        name = f"m{i}{j}"
        a = (u, v, ZERO, ZERO) if mutate or (i, j) in ((0, 1), (2, 3)) else (ZERO, ZERO, u, v)
        b = tuple(Q(F(1, 2)) if k in (i, j) else ZERO for k in range(4))
        ps[name] = Point(name, a, b)
    return ps


def replay_roll(ps: dict[str, Point], high: tuple[Point, ...]) -> None:
    fan = rotate(10, 1, 1, 1)
    colours = {x.name: winners(x.axial) for x in ps.values()}
    for x in high:
        b = tuple(sum((u.a*h[k] for u, h in zip(x.trans, H, strict=True)), F(0)) for k in range(3))
        scores = tuple(Q(sum((u*v for u, v in zip(b, f, strict=True)), F(0))) for f in fan)
        js = winners(scores)
        require(len(js) == 1, "rolled cone tie")
        j = next(iter(js))
        if j > 0:
            colours[x.name] = {4+j}
    cap = Q(F(3, 4))
    require(all((cap-dist(x, y)).sign() >= 0 for x, y in combinations(ps.values(), 2) if colours[x.name] & colours[y.name]), "rolled gap")
    print("exact: rolled frame (10,1,1,1) squared diameter <= 3/4")


def main() -> None:
    ps = points("--mutate" in argv)
    for x in ps.values():
        for v in (x.axial, x.trans):
            require(len(v) == 4 and dot(v, (ONE,)*4) == ONE and all(q.sign() >= 0 for q in v), f"bad barycentrics: {x}")
        require(dist(x, x) == ZERO, f"not on sphere: {x}")
    pairs = tuple(combinations(ps.values(), 2))
    require(all((ONE-dist(x, y)).sign() >= 0 for x, y in pairs), "inadmissible pair")
    high = tuple(p for p in ps.values() if (dot(p.trans, p.trans)-Q(F(1, 4)+F(25, 512))).sign() > 0)
    require(len(high) == 10, "cutoff")
    require(all(not (winners(x.axial) & winners(y.axial) and winners(x.trans) & winners(y.trans)) for x, y in combinations(high, 2) if dist(x, y) == ONE), "direct blocker")
    for k, (a, b) in enumerate(CORE):
        q, x, y = (ps[f"q{k}"], ps[a], ps[b])
        require(all(dist(u, v) == ONE for u, v in combinations((q, x, y), 2)), f"missing loan triangle: {k}")
        i, other = next(iter(winners(x.axial))), next(iter(winners(y.axial)))
        js = winners(x.trans) & winners(y.trans)
        require(i != other and {i, other} <= winners(q.axial) and len(js) == 1 and k not in js and winners(q.trans) == {k}, f"wrong branch lists: {k}")
        j = next(iter(js))
        lists = ({i}, {other}, {i, 4+j}, {other, 4+j})
        edges = ((0, 2), (1, 3), (2, 3))

        def extends(skip: set[int]) -> bool:
            return any(all(u in skip or v in skip or c[u] != c[v] for u, v in edges) for c in product(*lists))

        require(not extends(set()) and all(extends({v}) for v in range(len(lists))), f"not minimal: {k}")
        print(f"recycle {k}: {a},{b} forced to {4+j}; contact deletions {i},{other}")
    print("exact: 14 admissible points, no direct unit pair in aligned frame, four deletion-minimal branch cores")
    replay_roll(ps, high)


if __name__ == "__main__":
    main()
