#!/usr/bin/env python3
"""Exact rigid two-pin forks for the eight named rolls."""

# /// script
# dependencies = ["numpy"]
# ///
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from sys import argv

from unions import Perm, require, roll_scores, sqrt_bounds

type Edge = tuple[int, int]
type Placement = tuple[Perm, Perm]
type Aff = tuple[F, F]
type Frame = tuple[int, bool]
PERMS = tuple(permutations(range(4)))
PLACEMENTS: tuple[Placement, ...] = tuple((a, b) for a, b in product(PERMS, PERMS))
IDENTITY = (0, 1, 2, 3)
BASE: Placement = (IDENTITY, IDENTITY)
C_EDGES: tuple[Edge, Edge] = ((1, 3), (1, 2))
A_EDGES: tuple[Edge, Edge] = ((0, 1), (2, 3))
C_LARGE = (F(5, 9), F(9, 20))  # mass at the same transverse index, not necessarily max
RAD = F(79, 162)
A_LO, A_HI = ((1 + w) / 2 for w in sqrt_bounds(RAD))
A_SQUARE_OFFSET = (1 - RAD) / 4  # a^2-a = -offset


def parity(p: Perm) -> bool:
    return sum(a > b for i, a in enumerate(p) for b in p[i + 1 :]) % 2 == 1


def frame(p: Placement) -> Frame:
    return p[1][0], parity(p[1])


@cache
def weight(t: int, first: bool) -> Aff:
    if t:
        return (F(17 if first else 3, 20), F(0))
    return (F(0), F(1)) if first else (F(1), F(-1))


def multiply(a: Aff, b: Aff) -> Aff:
    c, d = a
    e, f = b
    return c * e - d * f * A_SQUARE_OFFSET, c * f + d * e + d * f


@cache
def slack(x: int, y: int, pa: Perm, pc: Perm) -> int:
    c, d = F(-1, 4), F(0)
    for i, j in product(range(2), repeat=2):
        if A_EDGES[x][i] == pa[A_EDGES[y][j]]:
            a, b = multiply(weight(x, i == 0), weight(y, j == 0))
            c, d = c + a, d + b
        if C_EDGES[x][i] == pc[C_EDGES[y][j]]:
            m, n = C_LARGE[x], C_LARGE[y]
            c += (m if i == 0 else 1 - m) * (n if j == 0 else 1 - n)
    if c == d == 0:
        return 0
    lo, hi = sorted((c + d * A_LO, c + d * A_HI))
    require(lo > 0 or hi < 0, "unresolved exact slack")
    return 1 if lo > 0 else -1


@cache
def relative(a: Perm, b: Perm) -> Perm:
    return tuple(a.index(j) for j in b)


@cache
def compatible(a: Placement, b: Placement) -> bool:
    ra, rc = relative(a[0], b[0]), relative(a[1], b[1])
    return all(slack(x, y, ra, rc) >= 0 for x, y in product(range(2), repeat=2))


def find(domains: tuple[tuple[Placement, ...], ...]) -> tuple[Placement, ...] | None:
    if not domains:
        return ()
    j = min(range(len(domains)), key=lambda i: len(domains[i]))
    rest = domains[:j] + domains[j + 1 :]
    for k in domains[j]:
        ans = find(tuple(tuple(p for p in d if compatible(k, p)) for d in rest))
        if ans is not None:
            return (k, *ans)
    return None


def geometry() -> None:
    alpha, beta = F(357, 794), F(437, 794)
    t2 = F(61, 242)
    require(
        t2 - alpha * beta < min(F(1, 200), (F(1, 3) - alpha * beta) / 18), "pin strip"
    )
    require(17 * (beta - alpha) > 1, "opposite strips intersect")
    scores = roll_scores(aligned=False)

    def winner(i: int, j: int, a: F) -> int:
        vals = [a * r + (1 - a) * s for r, s in zip(scores[i], scores[j], strict=True)]
        require(vals.count(max(vals)) == 1, "pin cone tie")
        t = vals.index(max(vals))
        require(t in (i, j), "nonincident cone")
        return t

    for i, j in permutations(range(4), 2):
        for a in C_LARGE:
            winner(i, j, a)
    for q in PERMS:
        pins = q[0] == 0
        i = winner(q[1], q[3], C_LARGE[0])
        j = winner(q[1], q[2], C_LARGE[1])
        require((pins and i == j) == (pins and not parity(q)), "wrong roll at fork")

    for ra, rc, x, y in product(PERMS, PERMS, range(2), range(2)):
        if slack(x, y, ra, rc) != 0:
            continue
        ax_y = {ra[i] for i in A_EDGES[y]}
        c_y = tuple(rc[i] for i in C_EDGES[y])
        require(
            x != y and set(A_EDGES[x]).isdisjoint(ax_y), "unclassified axial unit edge"
        )
        require(
            set(C_EDGES[x]) & set(c_y) == {C_EDGES[x][0]} and c_y[0] == C_EDGES[x][0],
            "unclassified transverse unit edge",
        )


def main() -> None:
    m = F(14, 25) if "--mutate" in argv else C_LARGE[0]
    require(m * C_LARGE[1] == F(1, 4), "pin edge not unit")
    require((3 * F(1, 2) - 2 * (m * m + (1 - m) ** 2)) == RAD, "first axial norm")
    y = C_LARGE[1]
    require(F(3, 2) - 2 * (y * y + (1 - y) ** 2) == F(7, 10) ** 2, "second axial norm")
    geometry()
    require(slack(0, 1, *BASE) == 0, "base fork not unit")
    eligible = tuple(p for p in PLACEMENTS if compatible(BASE, p))
    buckets = tuple(
        (i, sign)
        for i, sign in product(range(4), (False, True))
        if (i, sign) != frame(BASE)
    )
    domains = tuple(tuple(p for p in eligible if frame(p) == k) for k in buckets)
    ans = find(domains)
    counts = [len(d) for d in domains]
    require(
        len(eligible) == 213 and counts == [45, 6, 6, 19, 22, 27, 32],
        "placement census",
    )
    require(ans is None, f"eight-hit cover found: {ans}")
    print(f"exact: cones and unit edges classified; 213/576; domains {counts}")
    print("exact: at least one good frame among eight for every admissible pool subset")


if __name__ == "__main__":
    main()
