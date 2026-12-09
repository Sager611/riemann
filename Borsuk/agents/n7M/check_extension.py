"""Exact box exclusion for adding z_11 to the exhibited 168-cap base."""

import argparse
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

from check_restricted import ALL, C, GAMMA, N, Ray, dot, load, neg

GRID = 1 << 28
LIMIT = 100_000
MASK = 11
TAU = Q(1, 1000)
Constraint = tuple[Ray, int]
Box = tuple[list[int], list[int]]


def scaled_upper(r: Ray, k: Q) -> int:
    """Integer upper bound on GRID * k * ||r||, valid for either sign."""
    floor_abs = isqrt(GRID**2 * k.numerator**2 * dot(r, r) // k.denominator**2)
    return floor_abs + 1 if k >= 0 else -floor_abs


def can_hit_sphere(lo: list[int], hi: list[int]) -> bool:
    need = -sum(lo)
    if need < 0 or need > sum(y - x for x, y in zip(lo, hi, strict=True)):
        return False
    minimum = sum((0 if x <= 0 <= y else min(abs(x), abs(y)))**2 for x, y in zip(lo, hi, strict=True))
    if minimum > GRID**2:
        return False
    maximum = sum(x*x for x in lo)
    # For X in [lo,hi], X² <= (lo+hi)X-lo*hi. Maximise the sum subject to sum X=0.
    order = sorted(range(N), key=lambda i: lo[i] + hi[i], reverse=True)
    for i in order:
        d = min(need, hi[i] - lo[i])
        maximum += d * (lo[i] + hi[i])
        need -= d
    return maximum >= GRID**2


def ceildiv(x: int, y: int) -> int:
    return -(-x // y)


def tighten(lo: list[int], hi: list[int], rows: list[Constraint]) -> bool:
    for a, b in rows:
        slack = b - sum(t*(x if t > 0 else y) for t, x, y in zip(a, lo, hi, strict=True))
        if slack < 0:
            return False
        for i, t in enumerate(a):
            if t > 0:
                hi[i] = min(hi[i], lo[i] + ceildiv(slack, t))
            elif t < 0:
                lo[i] = max(lo[i], hi[i] - ceildiv(slack, -t))
    return True


def pair_halfspaces() -> list[Constraint]:
    base = load(Path(__file__).with_name("jointpairs_free.json"), {2, 3, 4, 5}, {2})
    comp = MASK ^ ALL
    signed: list[tuple[Ray, Q]] = []
    for r, b in base:
        if b & MASK:
            signed.append((neg(r), C + TAU))
        if b & comp:
            signed.append((r, C + TAU))
        if b & MASK == MASK:
            signed.append((neg(r), -GAMMA + TAU))
        if b & comp == comp:
            signed.append((r, -GAMMA + TAU))
    return [(r, scaled_upper(r, k)) for r, k in sorted(set(signed), key=lambda pair: (pair[1], pair[0]))]


def boxes() -> None:
    rows: list[Constraint] = [((1,)*N, 0), ((-1,)*N, 0), *pair_halfspaces()]
    stack: list[Box] = [([-GRID]*N, [GRID]*N)]
    count = 0
    while stack:
        lo, hi = stack.pop()
        count += 1
        if count > LIMIT:
            raise ValueError(f"unresolved frontier: {len(stack)+1} boxes at visit {count}")
        for _ in range(4):
            if not tighten(lo, hi, rows) or not can_hit_sphere(lo, hi):
                break
        else:
            i = max(range(N), key=lambda j: hi[j]-lo[j])
            if hi[i]-lo[i] <= 1:
                raise ValueError(f"unresolved grid box: {lo}, {hi}")
            mid = (lo[i]+hi[i]) // 2
            l2, h1 = lo.copy(), hi.copy()
            l2[i], h1[i] = mid, mid
            stack.extend(((lo, h1), (l2, hi)))
    print(f"Mask {MASK}: no unit extension after {count} boxes, {len(rows)} halfspaces, slack {TAU}.")


Poly = tuple[Q, ...]
MON = [(i, j) for i in range(1, N) for j in range(i, N)]
ROUND = 10**12


def slacks() -> list[Poly]:
    s = [(Q(1), *(Q(0) for _ in range(N-1)))]
    for i in range(N):
        a = tuple(Q(j == i) if i < N-1 else Q(-1) for j in range(N-1))
        s.extend([(Q(1), *a), (Q(1), *(-x for x in a))])
    for r, b in pair_halfspaces():
        scale = max(abs(x) for x in r)
        s.append((Q(b, GRID*scale), *(Q(r[-1]-r[i], scale) for i in range(N-1))))
    return s


def product(a: Poly, b: Poly) -> Poly:
    return (
        a[0]*b[0],
        *(a[0]*b[i] + a[i]*b[0] for i in range(1, N)),
        *(a[i]*b[j] + (a[j]*b[i] if i != j else 0) for i, j in MON),
    )


def slack_replay() -> None:
    s = slacks()
    path = Path(__file__).with_name("extension_sos.json")
    if path.stat().st_size > 20_000:
        raise ValueError("oversize certificate")
    terms = json.loads(path.read_text(encoding="utf-8"))
    if type(terms) is not list or not 0 < len(terms) <= 280:
        raise ValueError("invalid term count")
    p = [Q(0)]*(N+len(MON))
    for row in terms:
        if type(row) is not list or len(row) != 3 or any(type(t) is not int for t in row):
            raise ValueError("invalid product row")
        i, j, m = row
        if not 0 <= i <= j < len(s) or not 0 < m < 10**17:
            raise ValueError("invalid slack index or coefficient")
        for k, q in enumerate(product(s[i], s[j])):
            p[k] += Q(m, ROUND) * q
    bound = p[0] + sum(abs(t) for t in p[1:N]) + sum(abs(t+2) for t in p[N:])
    if bound >= 1:
        raise ValueError("rounded product bound does not exclude the unit sphere")
    print(f"Mask {MASK}: no unit extension; {len(terms)} products, norm² < {ceildiv(10**6*bound.numerator, bound.denominator)}/1000000 + 1/1000000, slack {TAU}.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--boxes", action="store_true")
    if cli.parse_args().boxes:
        boxes()
    else:
        slack_replay()
