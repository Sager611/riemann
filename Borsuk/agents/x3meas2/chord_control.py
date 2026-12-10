"""Exact placement falsifying the proposed depth-weighted projection bound."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import combinations

from four_check import CUT, T2

type Point = tuple[Q, Q, Q, Q]


def d2(x: Point, y: Point) -> Q:
    """Squared distance in the orthonormal coordinate frame."""
    return sum(((u - v) ** 2 for u, v in zip(x, y, strict=True)), Q(0))


def need(*, ok: bool, reason: str) -> None:
    """Reject a different geometry even with assertions disabled."""
    if not ok:
        raise ValueError(reason)


def check(*, mutate: bool) -> tuple[frozenset[int], ...]:
    """Verify diameter, radius, owners, full far graph and exact deletions."""
    c, s = Q(7599, 12401), Q(9800, 12401)
    o = Q(0)
    refs = ((c, -s, o, o), (c, s, o, o), (Q(-1), o, o, o))
    top = 2 + 2 * c
    b = Q(9, 20)
    pts = (
        (Q(455, 1000), Q(-768, 1000), o, b),
        (Q(-150, 1000), Q(-772, 1000), o, b),
        (Q(140, 1000), Q(881, 1000), b, o),
        (Q(140, 1000), Q(8809, 10000), b, o),
    )
    need(ok=c > 0 and c * c + s * s == 1, reason="centred contacts")
    all_pts = refs + pts
    need(
        ok=len(set(all_pts)) == len(all_pts)
        and max(d2(x, y) for x, y in combinations(all_pts, 2)) == top,
        reason="unit cap and diameter",
    )
    need(
        ok=Q(773, 2500) <= 1 / top <= CUT and 16 * b * b > top, reason="band and depth",
    )
    need(ok=all(d2(x, (o, o, o, o)) <= 1 for x in all_pts), reason="ball")
    dist = tuple(tuple(d2(x, p) for p in refs) for x in pts)
    owners = (0, 0, 1, 1)
    need(
        ok=all(
            row[owner] < min(v for j, v in enumerate(row) if j != owner)
            for row, owner in zip(dist, owners, strict=True)
        ),
        reason="strict owners",
    )
    pairs = frozenset(
        (i, j) for i, j in combinations(range(4), 2) if d2(pts[i], pts[j]) >= T2 * top
    )
    need(ok=pairs == {(0, 2), (0, 3), (1, 2), (1, 3)}, reason="exact far K2,2")
    diff2 = d2(pts[0], pts[1])  # Same transverse coordinates.
    need(ok=diff2 > Q(20 if mutate else 17, 10) * b * b, reason="weighted chord")
    return tuple(
        frozenset(j for j, v in enumerate(row) if v >= T2 * top) for row in dist
    )


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    print("Actual deleted contact colours:", check(mutate=args.mutate))  # noqa: T201
