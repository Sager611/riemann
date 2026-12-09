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
IDENTITY = (0, 1, 2, 3)
BASE: Placement = (IDENTITY, IDENTITY)
C_EDGES: tuple[Edge, Edge] = ((1, 3), (1, 2))
A_EDGES: tuple[Edge, Edge] = ((0, 1), (2, 3))
C_LARGE = (F(5, 9), F(9, 20))  # mass at the same transverse index, not necessarily max
RAD = F(79, 162)
A_LO, A_HI = ((1+w)/2 for w in sqrt_bounds(RAD))
A_SQUARE_OFFSET = (1-RAD)/4  # a^2-a = -offset


def parity(p: Perm) -> bool:
    return sum(a > b for i, a in enumerate(p) for b in p[i+1:]) % 2 == 1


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
    return c*e-d*f*A_SQUARE_OFFSET, c*f+d*e+d*f


@cache
def slack(x: int, y: int, pa: Perm, pc: Perm) -> int:
    c, d = F(-1, 4), F(0)
    for i, j in product(range(2), repeat=2):
        if A_EDGES[x][i] == pa[A_EDGES[y][j]]:
            a, b = multiply(weight(x, i == 0), weight(y, j == 0))
            c, d = c+a, d+b
        if C_EDGES[x][i] == pc[C_EDGES[y][j]]:
            m, n = C_LARGE[x], C_LARGE[y]
            c += (m if i == 0 else 1-m)*(n if j == 0 else 1-n)
    if c == d == 0:
        return 0
    l, h = sorted((c+d*A_LO, c+d*A_HI))
    require(l > 0 or h < 0, 'unresolved exact slack')
    return 1 if l > 0 else -1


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
    rest = domains[:j]+domains[j+1:]
    for k in domains[j]:
        ans = find(tuple(tuple(p for p in d if compatible(k, p)) for d in rest))
        if ans is not None:
            return (k, *ans)
    return None


def main() -> None:
    m = F(14, 25) if '--mutate' in argv else C_LARGE[0]
    require(m*C_LARGE[1] == F(1, 4), 'pin edge not unit')
    require((3*F(1, 2)-2*(m*m+(1-m)**2)) == RAD, 'first axial norm')
    y = C_LARGE[1]
    require(F(3, 2)-2*(y*y+(1-y)**2) == F(7, 10)**2, 'second axial norm')
    scores = roll_scores(aligned=False)
    for (i, j), a in zip(C_EDGES, C_LARGE, strict=True):
        vals = [a*r+(1-a)*s for r, s in zip(scores[i], scores[j], strict=True)]
        require(vals[1] > max(vals[0], vals[2], vals[3]), 'fork misses cone 1')
    require(slack(0, 1, *BASE) == 0, 'base fork not unit')
    eligible = tuple(p for p in product(PERMS, repeat=2) if compatible(BASE, p))
    buckets = tuple((i, sign) for i, sign in product(range(4), (False, True)) if (i, sign) != frame(BASE))
    domains = tuple(tuple(p for p in eligible if frame(p) == k) for k in buckets)
    ans = find(domains)
    print(f'exact: {len(eligible)}/576 compatible with base; domains {[len(d) for d in domains]}')
    if ans is None:
        print('exact: no eight-hit cover by individually blocking rigid pin forks')
    else:
        all_p = (BASE, *ans)
        require(len({frame(p) for p in all_p}) == 8, 'missing frame')
        require(all(compatible(p, q) for p, q in product(all_p, repeat=2)), 'invalid union')
        print(f'exact: eight named rolls blocked by {all_p}')


if __name__ == '__main__':
    main()
