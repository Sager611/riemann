"""All-frame predicate and exact finite escapes for the circle-free loan chain."""

# ruff: noqa: D103, FBT001, INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product

from check import (
    CHAIN,
    H,
    Branch,
    Edges,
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
            1 / (a*a + s),
            plus(plus(scale(a*a - s, h), scale(2 * dot(v, h), v)), scale(Q(2*a), cross(v, h))),
        )
        for h in H
    )


def winners(points: tuple[Vec, ...], sites: Sites) -> Wins:
    return tuple(best(x[3:], sites) for x in points)


def copies(wins: Wins) -> tuple[Branch, ...]:
    return tuple((i, c, j) for i, (c, w) in enumerate(zip(CONTACTS, wins, strict=True)) for j in w)


def bad(wins: Wins) -> bool:
    recycle = tuple(0 in w for w in wins)
    dd = tuple(bool((set(wins[i]) & set(wins[i+1])) - {0}) for i in (1, 3))
    return any(recycle[2*i] and recycle[2*j+1] and all(dd[i:j]) for i in range(3) for j in range(i, 3))


def dedicated(wins: Wins) -> bool:
    return all(0 not in w for w in wins) and all(set(wins[i]).isdisjoint(wins[j]) for i, j in EDGES)


def trial(points: tuple[Vec, ...]) -> None:
    for cap in (1, 2, 3, 4):
        for q in product(range(cap + 1), range(-cap, cap+1), range(-cap, cap+1), range(-cap, cap+1)):
            if q == (0, 0, 0, 0) or max(map(abs, q)) != cap:
                continue
            w = winners(points, fan(q))
            if dedicated(w) and all(len(wi) == 1 for wi in w):
                print("strict dedicated-only frame", q, w)
                return
    print("no dedicated-only frame in short rational list")


def main() -> None:
    p = ArgumentParser()
    p.add_argument("--trial", action="store_true")
    args = p.parse_args()
    points = make_chain(CHAIN, shorten=False)
    verify_extension(points, EDGES)
    require(tuple(best(x[:3], H) for x in points) == tuple((i,) for i in CONTACTS), "chain contact lists changed")
    for roll in (0, 60):
        w = winners(points, align(roll))
        require(bad(w) == (not covers(copies(w), EDGES)), "predicate mismatch")
        print(roll, w, "bad", bad(w))
    for i, x in enumerate(points):
        b = x[3:]
        s = sum(b, Q(0))
        print("axis screen", i, float(s), float(s*s - sq(b)), float(3*s*s - sq(b)))
    if args.trial:
        trial(points)
    else:
        require(all(sq(h) == 3 for h in H) and all(dot(f, g) == -1 for f, g in combinations(H, 2)), "base frame changed")


if __name__ == "__main__":
    main()
