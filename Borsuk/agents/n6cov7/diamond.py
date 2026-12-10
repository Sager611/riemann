"""Exact diamond: both maximal-height opposite axes fail; a different axis works."""

# ruff: noqa: D103, INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, pairwise

from check import (
    CHAIN,
    H,
    Vec,
    best,
    branches,
    covers,
    diff,
    dot,
    make_chain,
    plus,
    require,
    root_bounds,
    scale,
    sq,
)


def lens(centre: Vec, v: Vec) -> Vec:
    """Reflect a vector of square 3/4 in the orthogonal complement of the chord."""
    ray = (
        *diff(scale(Q(1, 10), H[0]), scale(Q(7), v)),
        *plus(scale(Q(1, 2) - root_bounds(519, 1)[0] / 50, H[0]), v),
    )
    pole = (Q(0), Q(0), Q(0), *scale(Q(-1, 2), H[0]))
    return plus(centre, plus(pole, scale(-2 * dot(ray, pole) / sq(ray), ray)))


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="swap the lenders")
    args = parser.parse_args()
    centre = (*scale(Q(3, 100), H[0]), *scale(Q(201, 1000), H[0]))
    u = tuple(Q(7 * t, 40 * 403) for t in (874, -714, -160))
    chord = (*scale(Q(1, 7), u), *u)
    poles = (plus(centre, chord), diff(centre, chord))
    lenders = tuple(
        lens(centre, tuple(Q(t, 500) for t in v)) for v in ((-18, 9, 9), (9, -18, 9))
    )
    pts = (*make_chain(CHAIN, shorten=False), *poles, *lenders)
    edges = frozenset((*pairwise(range(6)), (6, 7), (6, 8), (6, 9), (7, 8), (7, 9)))
    roots = root_bounds(1, 2)
    for i, x in enumerate(pts):
        require(sq(x) < Q(3, 8) and sq(x[3:]) > Q(5, 32) ** 2, f"norm/height {i}")
        for h in H:
            distances = (sq(x) + Q(3, 8) - k * dot(x[:3], h) for k in roots)
            require(all(d < 1 for d in distances), f"contact {i}")
        if i >= 6:
            require(best(x[:3], H) == (0,), f"nearest contact {i}")
    for i, j in combinations(range(len(pts)), 2):
        d = sq(diff(pts[i], pts[j]))
        require(d == 1 if (i, j) in edges else d < 1, f"edge status {i}/{j}")
    max_height = max(sq(x[3:]) for x in pts)
    maxima = tuple(i for i, x in enumerate(pts) if sq(x[3:]) == max_height)
    require(maxima == (6, 7), "height maxima")
    for i, p in enumerate(poles):
        b, c = p[3:], lenders[1 - i if args.mutate else i][3:]
        bc = dot(b, c)
        require(bc < 0 and 3 * bc**2 > sq(b) * sq(c), f"all-roll recycle {i}")
    ab = dot(poles[0][3:], poles[1][3:])
    require(ab < 0 and 3 * ab**2 < max_height**2, "deletion roll loses dedication")
    copies = branches(pts, 0)
    repair = (0, 4, 5, 1, 6, 4, 2, 5, 4, 0, 0)
    require(repair in covers(copies, edges), "missing full-list repair")
    print("unit diamond; both opposite maxima blocked for every roll")
    print("roll-zero repair:", tuple(zip(copies, repair, strict=True)))


if __name__ == "__main__":
    main()
