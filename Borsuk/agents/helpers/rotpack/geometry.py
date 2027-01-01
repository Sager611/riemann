"""Exact geometry replay using only integer interval endpoints."""
from __future__ import annotations

from itertools import combinations
from math import isqrt
from typing import TypeAlias

from data import COORD_SCALE, DEN, LABELS, V, Mid, Witness, int_vec, require

RK, Q = 10**15, 10**34
IV: TypeAlias = tuple[int, int]
Pt: TypeAlias = tuple[IV, ...]
SUPPORT_LABELS = tuple((axis, sign) for axis in LABELS for sign in (1, -1))
MATES = frozenset((2*i, 2*i+1) for i in range(len(V)))
CROSS = tuple((i, j) for i, j in combinations(range(len(SUPPORT_LABELS)), 2)
              if (i, j) not in MATES)


def check_mask(mates: frozenset[tuple[int, int]]) -> None:
    expected = frozenset((i, j) for i, j in combinations(range(50), 2)
                         if SUPPORT_LABELS[i][0] == SUPPORT_LABELS[j][0]
                         and SUPPORT_LABELS[i][1] == -SUPPORT_LABELS[j][1])
    require(len(SUPPORT_LABELS) == len(set(SUPPORT_LABELS)) == 50
            and len(mates) == 25 and mates == expected
            and len(CROSS) == 1200, "support pair mask")


def ratio(num: int, den: int) -> IV:
    lo, rem = divmod(Q*num,den)
    return lo,lo+(rem!=0)


def plus(a: IV, b: IV) -> IV:
    return a[0]+b[0],a[1]+b[1]


def minus(a: IV, b: IV) -> IV:
    return a[0]-b[1],a[1]-b[0]


def root(num: int, den: int, sign: int) -> IV:
    if sign==0:
        return 0,0
    n = Q*Q*num
    lo = isqrt(n//den)
    hi = lo+(lo*lo*den!=n)
    return (lo,hi) if sign>0 else (-hi,-lo)


def direction(v: tuple[int,...], num: int, den: int) -> Pt:
    """Coordinate intervals for (v / |v|) sqrt(num/den)."""
    sqnorm = sum(t*t for t in v)
    return tuple(root(num*t*t,den*sqnorm,t) for t in v)


def dist(a: Pt, b: Pt) -> IV:
    lo = hi = 0
    for aa,bb in zip(a,b,strict=True):
        l,h = minus(aa,bb)
        lo += 0 if l<=0<=h else min(l*l,h*h)
        hi += max(l*l,h*h)
    return lo,hi


def supports(mid: Mid) -> list[Pt]:
    x = []
    for v, d in zip(mid, V, strict=True):
        a = tuple(ratio(t, DEN) for t in v)
        b = direction(d, 1, 4)
        x += [tuple(f(t, u) for t, u in zip(a, b, strict=True)) for f in (plus, minus)]
    return x


def verify_row(mid: Mid, w: Witness, jlo: int) -> dict[str, int]:
    q2 = Q*Q
    zero = ((0,0),)*5
    x = supports(mid)
    r = w['r']
    require(type(r) is int and 314*RK<1000*r<366*RK,'r outside open interval')
    rho = r*q2//RK
    gaps: dict[str,int] = {}

    def lower(name: str, gap: int, indices: tuple[int,...]) -> None:
        require(gap>=0,f'{name} {indices}, certified slack lower bound {gap/q2:.4g}')
        gaps[name] = min(gaps.get(name,q2),gap)

    for i,a in enumerate(x):
        lower('X norms',rho-dist(a,zero)[1],(i,))
    # Mates are exactly unit distance by construction; all other pairs are checked.
    for i, j in CROSS:
        lower('X cross', q2-dist(x[i], x[j])[1], (i, j))

    vv = w['contacts']
    require(len(vv)>=2 and all(int_vec(v) and any(v) and sum(v)==0 for v in vv),'contact directions')
    require(not any(map(sum,zip(*vv,strict=True))),'contact balance')
    # Each contact has squared norm exactly r/RK; the positive balance uses |v|.
    c = [direction(tuple(v),r,RK) for v in vv]
    for i,j in combinations(range(len(c)),2):
        lower('contact cross',q2-dist(c[i],c[j])[1],(i,j))
    for i,a in enumerate(c):
        for j,b in enumerate(x):
            lower('contact-X',q2-dist(a,b)[1],(i,j))

    ends, cells = w['ends'],w['cells']
    require(len(cells)==jlo and len(ends)==2*jlo, 'joint count')
    require(all(type(k) is int and 0<=k<5 for k in cells), 'cell label')
    require(len(set(cells))==jlo, 'distinct cell labels')
    require(all(int_vec(v) and sum(v)==0 for v in ends),'joint endpoints')
    # Distinct cells; each tentative chord is in the interior of its assigned convex cell.
    z = [tuple(ratio(t, COORD_SCALE) for t in v) for v in ends]
    for i,(a,v) in enumerate(zip(z,ends,strict=True)):
        k = cells[i//2]
        require(v[k]>max(t for j,t in enumerate(v) if j!=k),f'not in strict cell for endpoint {i}')
        lower('joint norms',rho-dist(a,zero)[1],(i,))
        for j,b in enumerate(x):
            lower('joint-X',q2-dist(a,b)[1],(i,j))
    # Shorten each segment to length 1; convexity preserves all other bounds.
    for i,j in combinations(range(len(z)),2):
        l,h = dist(z[i],z[j])
        if i//2==j//2:
            lower('joint length',l-q2,(i,j))
        else:
            lower('joint cross',q2-h,(i,j))
    return gaps


def certify(mid: list[Mid], ws: list[Witness], counts: list[int]) -> None:
    check_mask(MATES)
    worst: dict[str, tuple[int, int]] = {}
    for row, (v, w, count) in enumerate(zip(mid, ws, counts, strict=True)):
        try:
            gaps = verify_row(v, w, count)
        except ValueError as err:
            raise ValueError(f"geometry row {row}: {err}") from err
        for name, val in gaps.items():
            worst[name] = min(worst.get(name, (Q*Q, row)), (val, row))
    print(f"Certified: {len(mid)} geometry rows; all supplied J lower bounds.")
    for name, (val, row) in worst.items():
        print(f"  {name:13s} slack lower bound ≈{val/(Q*Q):.6g} (row {row})")
