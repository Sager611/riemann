"""Exact nonempty triangle case, with a fixed-frame failure and an adaptive repair."""

# ruff: noqa: D103, INP001, PLR2004, T201
from fractions import Fraction as Q
from itertools import combinations

from check import (
    CHAIN,
    H,
    Vec,
    align,
    best,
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
from frame_replay import EDGES, fan


def main() -> None:
    base = make_chain(CHAIN, shorten=False)
    centre = (*scale(Q(3, 100), H[0]), *scale(Q(201, 1000), H[0]))
    bad_frame = fan((20, 1, 1, 1))
    u = scale(Q(7, 40), diff(bad_frame[1], bad_frame[2]))
    chord = (*scale(Q(1, 7), u), *u)
    v = tuple(Q(j, 500) for j in (9, 9, -18))
    ray = (
        *diff(scale(Q(1, 10), H[0]), scale(Q(7), v)),
        *plus(scale(Q(1, 2) - root_bounds(519, 1)[0] / 50, H[0]), v),
    )
    pole: Vec = (Q(0), Q(0), Q(0), *scale(Q(-1, 2), H[0]))
    lens = plus(centre, plus(pole, scale(-2 * dot(ray, pole) / sq(ray), ray)))
    extras = (plus(centre, chord), diff(centre, chord), lens)
    edges = EDGES | frozenset(combinations(range(6, 9), 2))
    pts = base + extras
    roots = root_bounds(1, 2)
    for i, x in enumerate(pts):
        require(sq(x) < Q(3, 8) and sq(x[3:]) > Q(5, 32) ** 2, f"norm/height {i}")
        for h in H:
            require(
                all(sq(x) + Q(3, 8) - k * dot(x[:3], h) < 1 for k in roots),
                f"contact distance {i}",
            )
        if i >= 6:
            require(best(x[:3], H) == (0,), f"wrong nearest contact {i}")
    for i, j in combinations(range(9), 2):
        d = sq(diff(pts[i], pts[j]))
        require(d == 1 if (i, j) in edges else d < 1, f"wrong edge {i}/{j}")
    for f, expected in ((bad_frame, False), (align(0), True)):
        copies = tuple(
            (i, c, j)
            for i, x in enumerate(pts)
            for c in best(x[:3], H)
            for j in best(x[3:], f)
        )
        solutions = covers(copies, edges)
        print(copies, solutions[:1])
        require(bool(solutions) == expected, "unexpected fixture cover")
        if expected:
            require(
                (0, 4, 5, 1, 6, 4, 2, 5, 4, 0) in solutions,
                "missing roll-zero repair",
            )
        else:
            for dropped in (6, 7, 8):
                repair = covers(tuple(a for a in copies if a[0] != dropped), edges)
                if dropped == 8:
                    require(not repair, "deleting the lender repaired two recyclers")
                else:
                    require(
                        (6, 0, 1, 4, 2, 4, 0, 4) in repair,
                        "missing deletion repair",
                    )
                    print("delete", dropped, repair[0])


if __name__ == "__main__":
    main()
