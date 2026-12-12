"""Exact geometry for the localized-loan arcs and frame controls."""

# ruff: noqa: D103, INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations

from check import (
    CHAIN,
    H,
    Vec,
    best,
    cross,
    diff,
    dot,
    make_chain,
    plus,
    require,
    root_bounds,
    scale,
    sq,
)
from diamond import lens

type Edge = tuple[int, int]
type Relations = tuple[frozenset[Edge], frozenset[Edge], frozenset[int]]
CENTRE = (*scale(Q(3, 100), H[0]), *scale(Q(201, 1000), H[0]))
R2, CUT, TAU = Q(3, 8), Q(5, 32), Q(1, 100)
U0 = (Q(7, 20), Q(-7, 20), Q(0))
NEG_H = tuple(scale(Q(-1), h) for h in H)


def turn(u: Vec, t: Q) -> Vec:
    """Rotate an equatorial vector by quaternion (1,t H0)."""
    return scale(
        1 / (1 + 3 * t**2),
        plus(scale(1 - 3 * t**2, u), scale(2 * t, cross(H[0], u))),
    )


def graph(pts: tuple[Vec, ...], fan: tuple[Vec, ...], recycle: int) -> Relations:
    """Retain all nearest and cone maximizers, including the future recycler."""
    contacts = tuple(frozenset(best(x[:3], H)) for x in pts)
    cones = tuple(frozenset(best(x[3:], fan)) for x in pts)
    high = tuple(sq(x[3:]) >= CUT**2 for x in pts)
    e = tuple(
        (i, j)
        for i, j in combinations(range(len(pts)), 2)
        if sq(diff(pts[i], pts[j])) == 1
    )
    return (
        frozenset((i, j) for i, j in e if contacts[i] & contacts[j]),
        frozenset(
            (i, j)
            for i, j in e
            if high[i] and high[j] and ((cones[i] & cones[j]) - {recycle})
        ),
        frozenset(
            i for i, x in enumerate(pts) if sq(x[3:]) <= CUT**2 or recycle in cones[i]
        ),
    )


def force_test(n: int, relations: Relations) -> tuple[bool, int]:
    """Test unforced closure from the forced literals to their complements."""
    contact, dedicated, forced = relations
    arrows = {(2 * i, 2 * j + 1) for i, j in contact}
    arrows |= {(2 * j, 2 * i + 1) for i, j in contact}
    arrows |= {(2 * i + 1, 2 * j) for i, j in dedicated}
    arrows |= {(2 * j + 1, 2 * i) for i, j in dedicated}
    r = [1 << i for i in range(2 * n)]
    for i, j in arrows:
        r[i] |= 1 << j
    for k, down in enumerate(r):
        for i in range(2 * n):
            if r[i] & (1 << k):
                r[i] |= down
    hits = any(r[2 * i] & (1 << (2 * j + 1)) for i in forced for j in forced)
    return hits, sum(bool(r[j] & (1 << i)) for i, j in arrows)


def diamond_control() -> None:
    """Replay the graph criteria on the inherited diamond with its chain."""
    u = tuple(Q(7 * t, 40 * 403) for t in (874, -714, -160))
    d = (*scale(Q(1, 7), u), *u)
    poles = (plus(CENTRE, d), diff(CENTRE, d))
    lenses = tuple(
        lens(CENTRE, tuple(Q(t, 500) for t in v)) for v in ((-18, 9, 9), (9, -18, 9))
    )
    pts = (*make_chain(CHAIN, shorten=False), *poles, *lenses)
    c, e_d, forced = graph(pts, NEG_H, 0)
    selected = {1, 3, 4, 6, 7}
    require(not selected & forced, "diamond escape forces a selected point")
    require(
        all(i in selected or j in selected for i, j in c), "diamond escape misses C",
    )
    require(
        not any(i in selected and j in selected for i, j in e_d), "diamond escape D",
    )
    require(
        force_test(len(pts), (c, e_d, forced)) == (False, 0), "diamond escape order",
    )
    for pole, other, lender in ((6, 7, 8), (7, 6, 9)):
        b, a = pts[pole][3:], pts[lender][3:]
        require(
            dot(b, a) < 0 and 3 * dot(b, a) ** 2 > sq(b) * sq(a), "forced pole lender",
        )
        for extra_q, extra_d in (
            (frozenset({other}), frozenset()),
            (frozenset(), frozenset({(6, 7)})),
        ):
            hit, _ = force_test(len(pts), (c, extra_d, extra_q | {lender}))
            require(hit, "opposite axis misses a roll case")
    print("diamond + chain: both axes fail every roll; escape has no returns")


def arc_control(*, mutate: bool) -> None:
    """Check the exact inequalities used for the whole two-arc fixture."""
    u1 = turn(U0, TAU)
    require(dot(H[0], U0) == dot(H[0], u1) == 0, "arc plane")
    require(sq(U0) == sq(u1) == Q(49, 200) and 12 * sq(U0) < 4, "arc radius/motion")
    alpha = Q(3, 100)
    arc_sq = sq(CENTRE) + Q(1, 4)
    require(arc_sq < R2 and sq(CENTRE[3:]) + sq(U0) > CUT**2, "arc norm/height")
    require(Q(1, 75) < (4 * alpha) ** 2, "arc contact maximizer")
    roots = root_bounds(1, 2)
    require(arc_sq + R2 + 5 * alpha * roots[1] < 1, "circle-contact distance")
    for h in H[1:]:
        n = diff(H[0], h)
        gap = dot(n, CENTRE[3:]) - abs(dot(n, U0))
        require(sq(n) < 9 and gap > 6 * TAU, "dedicated arc slack")
    d0, d1 = ((*scale(Q(1, 7), u), *u) for u in (U0, u1))
    v = (Q(91, 5000), Q(89, 5000), Q(-180, 5000))
    z = (*diff(scale(Q(1, 10), H[0]), scale(Q(7), v)), *plus(scale(Q(9, 200), H[0]), v))
    p = (Q(0), Q(0), Q(0), *scale(Q(-1, 2), H[0]))
    g = diff(p, scale(2 * dot(p, z) / sq(z), z))
    require(sq(g) == Q(3, 4) and dot(g, d0) == dot(g, d1) == 0, "lender reflection")
    k = Q(2, 3) + Q(1, 10**6)
    lam = (3 * k / 2 - 1) / (1 + 3 * k**2 / 4)
    gamma = 1 - k * lam
    require(
        0 < lam < TAU and (Q(1, 2) + lam) ** 2 + Q(3, 4) * gamma**2 == 1, "pin norm",
    )
    ends = tuple(plus(CENTRE, d) for d in (d0, scale(Q(-1), d0), d1, scale(Q(-1), d1)))
    lenders = tuple(
        plus(CENTRE, diff(scale(gamma, g), scale(2 * lam, d)))
        for d in (d0, scale(Q(-1), d0 if mutate else d1))
    )
    require(0 < sq(diff(*lenders)) < 1, "lender distance")
    for y in lenders:
        require(sq(y) < R2 and sq(y[3:]) > CUT**2, "lender norm/height")
        require(best(y[:3], H) == (0,), "lender nearest")
        require(best(y[3:], H) == (1,) and best(y[3:], NEG_H) == (0,), "lender frames")
        for h in H:
            require(
                all(sq(y) + R2 - a * dot(y[:3], h) < 1 for a in roots),
                "lender-contact distance",
            )
    pts = (*ends, *lenders)
    require(
        all(sq(diff(a, b)) <= 1 for a, b in combinations(pts, 2)), "endpoint diameter",
    )
    c, e_d, f = graph(pts, H, 1)
    require(f == {4, 5} and e_d == {(0, 1), (2, 3)}, "arc endpoint frame")
    require(c == e_d | {(0, 4), (1 if mutate else 3, 5)}, "exact endpoint loans")
    require(force_test(len(pts), (c, e_d, f)) == (False, 8), "forced halos meet")
    c, e_d, f = graph(pts, NEG_H, 0)
    require(f == {4, 5} and not e_d and len(c) == 4, "arc escape endpoints")
    require(Q(3, 2) > (1 + 3 * TAU**2) ** 2 and 6 * TAU**2 < 1, "path-length bounds")
    print("arc geometry: two distinct pinned phases; exact forced halos disjoint")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="pin one antipodal pair")
    args = parser.parse_args()
    diamond_control()
    arc_control(mutate=args.mutate)


if __name__ == "__main__":
    main()
