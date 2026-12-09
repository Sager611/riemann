"""Exact cyclic triangle tube and a shortest fixed-fan contradiction."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import floor
from sys import stdout

from fans import SCALE, Direction, Edge, Pattern, Point, geometry, graph, require
from loans import (
    Fan,
    _fans,
    common_axis,
    loan_signs,
    neighbours,
    search,
    sectors,
)

TWO_LEGS = 2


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


def split(pts: tuple[Point, ...]) -> tuple[tuple[Point, ...], tuple[Point, ...]]:
    """Split at the exact patch threshold."""
    patch = tuple(
        p for p in pts if 16*(p[2]**2-p[2]*p[3]+p[3]**2) > 3*SCALE**2
    )
    return patch, tuple(p for p in pts if p not in patch)


def rings(steps: int) -> tuple[Point, ...]:
    """Radius-flat patch circle in each owner, with only cross-owner edges."""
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
            q = Q(8162, 10000) * SCALE
            result.add((a, b, round(q*x), round(q*y)))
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
    bad = (Fan(0, 0, 4, 1), Fan(0, 0, 8, 2), Fan(0, 0, 0, 0))
    flipped = (Fan(0, 0, 1, 4), Fan(0, 0, 2, 8), bad[2])
    require(bad[0] in _fans(FOUR, (0, 2), adj), "owner 0 realized")
    require(bad[1] in _fans(FOUR, (1, 3), adj), "owner 1 realized")
    domains = tuple(
        {c for c in actual[i] & {0, 1, 2}
         if all(own[j] != c or (i, j) not in edges for j in (2, 3))}
        for i in (0, 1)
    )
    require(domains == ({2}, {2}), "both active domains equal {2}")
    require(loan_signs(bad, own, adj, actual) is None, "forced-sign path")
    without = neighbours(edges - {(0, 1)}, len(FOUR))
    require(loan_signs(bad, own, without, actual) is not None, "one-edge mutation")
    require(loan_signs(flipped, own, adj, actual) is not None, "flip both halves")
    stdout.write("7 points: nonempty domains, one-step contradiction, halves repair\n")


def _event_test() -> None:
    rays = ((1, 0), (3, 1), (0, 1), (-1, -1))
    pts = tuple((0, 0, a, b) for a, b in rays)
    got = tuple(sectors(pts, (0, 1, 2, 3)))
    require(got == ((3, 0, 4, 0, 8, 0), (2, 4, 0, 8, 0, 1)), "simultaneous ties")


def _between(x: Direction, lo: Direction, hi: Direction) -> bool:
    return lo[0]*x[1] - lo[1]*x[0] >= 0 > hi[0]*x[1] - hi[1]*x[0]


def _direct_axis(pts: tuple[Point, ...], own: Pattern, edges: set[Edge]) -> bool:
    # Independent replay: evaluate each event itself, not the 60° state sweep.
    rays = tuple((p[2], p[3]) for p in pts)
    perms = tuple(permutations((0, 3, 4)))  # 0 means not in either reserve.
    for a, b in set(rays):
        cuts = ((a, b), (-b, a-b), (b-a, -a))
        sec = tuple(next(k for k in range(3) if _between(x, cuts[k], cuts[(k+1)%3]))
                    for x in rays)
        keyed_edges = {(own[i], sec[i], own[j], sec[j]) for i, j in edges}
        for lab in product(perms, repeat=3):
            if all(not lab[a][b] or lab[a][b] != lab[c][d]
                   for a, b, c, d in keyed_edges):
                return True
    return False


def _reduce_common(pts: tuple[Point, ...], owners: Pattern, edges: set[Edge]) -> None:
    def has_axis(subset: list[int]) -> bool:
        subedges = {(i, j) for i, j in combinations(range(len(subset)), 2)
                    if (subset[i], subset[j]) in edges}
        subpts = tuple(pts[i] for i in subset)
        own = tuple(owners[i] for i in subset)
        return common_axis(subpts, own, neighbours(subedges, len(subpts)))

    subset = list(range(len(pts)))
    require(not has_axis(subset), "common obstruction")
    for i in range(len(pts)):
        trial = [j for j in subset if j != i]
        if not has_axis(trial):
            subset = trial
    require(not has_axis(subset), "reduced common obstruction")
    for i in subset:
        require(has_axis([j for j in subset if j != i]), "minimal")
    reduced = tuple(pts[i] for i in subset)
    own, lists = geometry(reduced)
    red_edges = graph(reduced)
    require(not _direct_axis(reduced, own, red_edges), "independent event audit")
    control = reduced[1:]
    require(_direct_axis(control, own[1:], graph(control)), "independent mutation")
    sol, _, _ = search(reduced, own, red_edges, lists)
    require(sol is not None, "independent rotations rescue the reduced witness")
    stdout.write(f"shared axis, deletion-minimal: {len(subset)} patch points\n")


def _main() -> None:
    _event_test()
    _fixed_test()
    for legs in (TWO_LEGS, 3):
        pts = tube(20, legs)
        patch, extra = split(pts)
        owners, lists = geometry(patch, extra)
        edges = graph(patch)
        adj = neighbours(edges, len(patch))
        axis = common_axis(patch, owners, adj)
        sol, counts, checked = search(patch, owners, edges, lists)
        stdout.write(f"tube-{legs}: n={len(pts)}, edges={len(edges)}, "
                     f"common-axis reserves={axis}, loan SAT={sol is not None}; "
                     f"options={counts}, checked={checked}\n")
        require(not axis and sol is not None, "tube outcomes")
        if legs == TWO_LEGS:
            _reduce_common(patch, owners, edges)
    pts = rings(15)
    own, lists = geometry(pts)
    edges = graph(pts)
    require(all(own[i] != own[j] for i, j in edges), "flat ring has only cross edges")
    sol, counts, checked = search(pts, own, edges, lists)
    stdout.write(f"rings: n={len(pts)}, edges={len(edges)}; options={counts}, "
                 f"checked={checked}, loan SAT={sol is not None}\n")
    require(sol is not None, "ring control")


if __name__ == "__main__":
    _main()
