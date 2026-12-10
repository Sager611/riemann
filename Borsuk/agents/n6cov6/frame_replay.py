"""Exact all-frame predicate and opposite-axis roll checks for the six-site chain."""

# ruff: noqa: D103, INP001, PLR2004, T201
from fractions import Fraction as Q
from itertools import combinations

from check import (
    CHAIN,
    Branch,
    Edges,
    H,
    Vec,
    align,
    best,
    covers,
    cross,
    dot,
    make_chain,
    plus,
    require,
    scale,
    sq,
    verify_extension,
)

EDGES: Edges = frozenset((i, i + 1) for i in range(5))
CONTACTS = (0, 0, 1, 1, 2, 2)
type Sites = tuple[Vec, ...]
type Wins = tuple[tuple[int, ...], ...]
type Quat = tuple[int, int, int, int]


def fan(q: Quat) -> Sites:
    a, *v0 = q
    v = tuple(map(Q, v0))
    s = sq(v)
    return tuple(
        scale(
            1 / (a * a + s),
            plus(
                plus(scale(a * a - s, h), scale(2 * dot(v, h), v)),
                scale(Q(2 * a), cross(v, h)),
            ),
        )
        for h in H
    )


def winners(points: tuple[Vec, ...], sites: Sites) -> Wins:
    return tuple(best(x[3:], sites) for x in points)


def copies(wins: Wins) -> tuple[Branch, ...]:
    return tuple(
        (i, c, j)
        for i, (c, w) in enumerate(zip(CONTACTS, wins, strict=True))
        for j in w
    )


def bad(wins: Wins) -> bool:
    recycle = tuple(0 in w for w in wins)
    dd = tuple(bool((set(wins[i]) & set(wins[i + 1])) - {0}) for i in (1, 3))
    return any(
        recycle[2 * i] and recycle[2 * j + 1] and all(dd[i:j])
        for i in range(3)
        for j in range(i, 3)
    )


def dedicated(wins: Wins) -> bool:
    return all(0 not in w for w in wins) and all(
        set(wins[i]).isdisjoint(wins[j]) for i, j in EDGES
    )


def check_fan(sites: Sites) -> None:
    require(
        len(sites) == 4
        and all(sq(h) == 3 for h in sites)
        and all(dot(f, g) == -1 for f, g in combinations(sites, 2)),
        "not a tetrahedral frame",
    )


def azimuth_side(b: Vec, site: Vec) -> int:
    c = dot(b, site) - dot(b, H[0]) * dot(site, H[0]) / 3
    k = dot(H[0], cross(site, b))
    require(c > 0 and 400 * k * k < 3 * c * c, "bearing error exceeds 1/20 radian")
    return int(k > 0) - int(k < 0)


def check_rolls(points: tuple[Vec, ...]) -> None:
    b = tuple(x[3:] for x in points)
    for i, v in enumerate(b):
        s = dot(v, H[0])
        if i in (0, 5):
            require(s < 0 and s * s > sq(v), f"not always strictly recycled: {i}")
        else:
            require(s >= 0 or 3 * s * s < sq(v), f"possibly recycled: {i}")
    zero, half = align(0), align(60)
    azimuth_side(b[1], half[1])
    azimuth_side(b[2], half[1])
    require(azimuth_side(b[3], zero[3]) == 1, "site 3 not above 240°")
    require(azimuth_side(b[4], zero[1]) == -1, "site 4 not below 360°")
    for roll, sites, expected in ((0, zero, False), (60, half, True)):
        w = winners(points, sites)
        require(bad(w) == (not covers(copies(w), EDGES)) == expected, f"roll {roll}")
        print(f"{roll}°: {w}; bad={expected}")


def main() -> None:
    points = make_chain(CHAIN, shorten=False)
    verify_extension(points, EDGES)
    require(
        tuple(best(x[:3], H) for x in points) == tuple((i,) for i in CONTACTS),
        "chain contact lists changed",
    )
    check_rolls(points)
    q = (1, -2, 0, -2)
    f = fan(q)
    check_fan(f)
    w = winners(points, f)
    require(
        w == ((2,), (3,), (1,), (3,), (1,), (2,)) and dedicated(w),
        "no strict escape",
    )
    print(f"Strict dedicated-only escape {q}: {w}")


if __name__ == "__main__":
    main()
