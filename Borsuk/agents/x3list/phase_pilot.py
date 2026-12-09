"""Exact cyclic triangle tube and a shortest fixed-fan contradiction."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import product
from math import floor
from sys import stdout

from fans import SCALE, Point, geometry, graph, require
from loans import Fan, common, loan_signs, neighbours, search, sectors


def _turn(p: Point) -> Point:
    a, b, c, d = p
    return -b, a - b, -d, c - d


def _row(a: Q, b: Q, c: Q, d: Q) -> Point:
    q = SCALE * Q(707106, 10**6)
    return floor(q * a), floor(q * b), floor(q * c), floor(q * d)


def tube(steps: int, legs: int) -> tuple[Point, ...]:
    """Real quarter-arcs, with a degeneracy split at each owner change."""
    result: set[Point] = set()
    ts = {Q(j, steps) for j in range(steps + 1)} | {Q(4141, 10000), Q(4143, 10000)}
    for t, leg in product(sorted(ts), range(legs)):
        cs, sn = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
        a, b = ((cs, Q(0)), (Q(0), cs), (-cs, -cs))[leg]
        p = _row(a - sn, b - sn, a + sn, b + sn)
        result.update((p, _turn(p), _turn(_turn(p))))
    return tuple(sorted(result))


def rings(steps: int) -> tuple[Point, ...]:
    """Opposite same-owner clashes on the radius-flat patch circle."""
    ds: set[tuple[Q, Q]] = set()
    for j in range(steps):
        t = Q(j, steps)
        cs, sn = (1 - t*t)/(1 + t*t), 2*t/(1 + t*t)
        a, b = cs + sn*Q(57735, 100000), 2*sn*Q(57735, 100000)
        ds.update(((a, b), (-a, -b), (b-a, b), (a-b, -b)))
    result: set[Point] = set()
    for k in range(3):
        a, b, _, _ = ((SCALE//3, 0, 0, 0), (0, SCALE//3, 0, 0),
                      (-SCALE//3, -SCALE//3, 0, 0))[k]
        for x, y in ds:
            result.add((a, b, round(Q(8162, 10000)*SCALE*x), round(Q(8162, 10000)*SCALE*y)))
    return tuple(sorted(result))


FOUR = (
    (30000, -35000000, 93640000, 0),
    (-35000000, 30000, -60000, 93610000),
    (35030000, 35000000, -93610000, -93640000),
    (35000000, 35030000, -93610000, -93640000),
)


def _fixed_test() -> None:
    own, actual = geometry(FOUR)
    edges = graph(FOUR)
    require(own == (0, 1, 0, 1), "ordered owners")
    require(all(li == frozenset(range(5)) for li in actual), "full actual lists")
    require(edges == {(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)}, "two triangles")
    adj = neighbours(edges, len(FOUR))
    points = (Fan(0, 0, 4, 1), Fan(0, 0, 8, 2), Fan(0, 0, 0, 0))
    require(loan_signs(points, own, adj, actual) is None, "opposing nonempty domains")
    flipped = (Fan(0, 0, 1, 4), Fan(0, 0, 2, 8), points[2])
    require(loan_signs(flipped, own, adj, actual) is not None, "opposite halves repair")
    stdout.write("7 points: fixed fans admit a one-step contradiction with nonempty domains\n")


def _main() -> None:
    _fixed_test()
    for legs in (2, 3):
        pts = tube(20, legs)
        patch = tuple(p for p in pts if 16*(p[2]**2-p[2]*p[3]+p[3]**2) > 3*SCALE**2)
        extra = tuple(p for p in pts if p not in patch)
        owners, lists = geometry(patch, extra)
        edges = graph(patch)
        ok = common(patch, neighbours(edges, len(patch)))
        sol, counts, compatible = search(patch, owners, edges, lists)
        stdout.write(f"tube-{legs}: n={len(pts)}, edges={len(edges)}, common={ok}; "
                     f"options={counts}, checked={compatible}, loan SAT={sol is not None}\n")
        if sol is not None:
            phase = next(sectors(patch, tuple(range(len(patch)))))
            for i in range(3):
                stdout.write(str([[sum(1 for j,c in enumerate(sol)
                                       if c==k and owners[j]==i and phase[h]>>j&1)
                                   for k in range(5)] for h in range(6)]) + "\n")
    pts = rings(15)
    own, lists = geometry(pts)
    edges = graph(pts)
    sol, counts, compatible = search(pts, own, edges, lists)
    stdout.write(f"rings: n={len(pts)}, edges={len(edges)}; "
                 f"options={counts}, checked={compatible}, loan SAT={sol is not None}\n")


if __name__ == "__main__":
    _main()
