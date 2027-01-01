"""Independent outward replay for arcunit/witness.json (including normalized owners)."""
from __future__ import annotations

import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from typing import TypedDict

GRID = 10**30
DELTA = F("1e-12")
TARGET = F(".9999")


def need(ok: bool, label: str) -> None:
    if not ok:
        raise SystemExit(f"FAIL: {label}")


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    @staticmethod
    def box(lo: F, hi: F) -> I:
        return I(lo.numerator*GRID//lo.denominator, -(-hi.numerator*GRID//hi.denominator))

    @staticmethod
    def q(x: F) -> I:
        return I.box(x, x)

    def __add__(self, y: I) -> I:
        return I(self.lo+y.lo, self.hi+y.hi)

    def __sub__(self, y: I) -> I:
        return I(self.lo-y.hi, self.hi-y.lo)

    def __mul__(self, y: I) -> I:
        vals = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(vals)//GRID, -(-max(vals)//GRID))

    def __truediv__(self, y: I) -> I:
        need(y.lo > 0, "positive divisor")
        vals = [F(a, b) for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I.box(min(vals), max(vals))

    def sq(self) -> I:
        a, b = self.lo**2, self.hi**2
        return I(0 if self.lo <= 0 <= self.hi else min(a, b)//GRID,
                 -(-max(a, b)//GRID))

    def sqrt(self) -> I:
        need(self.lo >= 0, "nonnegative radicand")
        return I(isqrt(self.lo*GRID), isqrt(self.hi*GRID)+1)


def atan(inv: int) -> I:
    value = sum((F((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(24)), F(0))
    return I.box(value, value+F(1, 49*inv**49))


PI = I.q(F(16))*atan(5)-I.q(F(4))*atan(239)
ZERO = I.q(F(0))
TWO = I.q(F(2))
Point = tuple[I, I, I, I]


def trig(deg: F) -> tuple[I, I]:
    quadrant = (deg+45)//90
    angle = I.q((deg-90*quadrant)/180)*PI
    need(-GRID < angle.lo <= angle.hi < GRID, "reduced angle")
    x = F(angle.lo+angle.hi, 2*GRID)
    err = F(angle.hi-angle.lo, 2*GRID)+F(1, factorial(32))
    cos = sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(16)), F(0))
    sin = sum(((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(16)), F(0))
    c, s = ((cos, sin), (-sin, cos), (-cos, -sin), (sin, -cos))[quadrant % 4]
    return I.box(c-err, c+err), I.box(s-err, s+err)


def d2(p: Point, q: Point) -> I:
    return sum(((x-y).sq() for x, y in zip(p, q, strict=True)), ZERO)


def normalized(p: Point, q: Point) -> tuple[Point, Point]:
    length = d2(p, q).sqrt()
    need(1-2*DELTA < F(length.lo, GRID) <= F(length.hi, GRID) < 1+2*DELTA,
         "normalization displacement")
    mid = [(x+y)/TWO for x, y in zip(p, q, strict=True)]
    off = [(y-x)/(TWO*length) for x, y in zip(p, q, strict=True)]
    return ((mid[0]-off[0], mid[1]-off[1], mid[2]-off[2], mid[3]-off[3]),
            (mid[0]+off[0], mid[1]+off[1], mid[2]+off[2], mid[3]+off[3]))


class Witness(TypedDict):
    r: F
    g: F
    width: F
    sites: list[list[F]]


def geometry(row: Witness) -> tuple[list[Point], list[Point], list[Point]]:
    r, g, w, rows = row["r"], row["g"], row["width"], row["sites"]
    need((r, g, w) == (F(".322"), F(".3"), F("120.04")), "cell")
    need(len(rows) == 48 and all(len(site) == 4 for site in rows), "24 pairs")
    c = 1-1/(2*r)
    need(-1 < c < 0 and 4*r*(1-c*c) < 1 and 2*r*(1-c) == 1, "contacts")
    a, b = I.q(r).sqrt(), I.q(r*(1-c*c)).sqrt()
    contacts: list[Point] = [(a, ZERO, ZERO, ZERO), (a*I.q(c), b, ZERO, ZERO),
                             (a*I.q(2*c*c-1), b*I.q(2*c), ZERO, ZERO)]
    pre: list[Point] = []
    for x, y, h, t in rows:
        need(h >= g, "preimage angular movement bound")
        cc, ss = trig(t)
        pre.append((I.q(x), I.q(y), I.q(h)*cc, I.q(h)*ss))
    post = [v for i in range(0, len(pre), 2) for v in normalized(pre[i], pre[i+1])]

    slack = F("1e-7")
    need(PI.lo > 3*GRID and DELTA/g < F(1, 2), "angular movement bound")
    angle = 400*DELTA  # arcsin(DELTA/h) <= 2*DELTA/h radians for h >= g
    low, high = [v[3] for v in rows[::2]], [v[3] for v in rows[1::2]]
    need(w-high[0] > slack+angle and low[-1]-240 > slack+angle, "cover endpoints")
    need(all(slack+2*angle < y-x < w-slack-2*angle for x, y in zip(low, high, strict=True)),
         "pair bearings and window width")
    need(all(w+x-y > slack+2*angle for x, y in zip(low[:-1], high[1:], strict=True)),
         "window overlap")
    need(all(y-x > slack+2*angle for x, y in zip(low[:-1], low[1:], strict=True)),
         "ordered right endpoints")
    for p in post:
        need(F(d2(p, (ZERO, ZERO, ZERO, ZERO)).hi, GRID) < r-slack, "ball")
        need(F((p[2].sq()+p[3].sq()).lo, GRID) > (g+slack)**2, "gate")
    for (i, p), (j, q) in combinations(enumerate(post+contacts), 2):
        if i >= len(post) or (i % 2 == 0 and j == i+1):
            continue  # contact identities and exact midpoint normalization
        need(F(d2(p, q).hi, GRID) < (1-slack)**2, f"cross distance {i},{j}")
    return pre, post, contacts


def digits(iv: I) -> str:
    step = GRID//10**12
    lo, hi = iv.lo//step, -(-iv.hi//step)
    return f"[{lo//10**12}.{lo%10**12:012d}, {hi//10**12}.{hi%10**12:012d}]"


def owners(sites: list[Point], contacts: list[Point], label: str) -> list[int]:
    points = sites+contacts
    groups: list[int] = []
    gaps: list[tuple[I, int, int]] = []
    for i, p in enumerate(points):
        # Scores are squared distances. Their difference cancels ||p||² and ||contact||².
        winner = min(range(3), key=lambda k: d2(p, contacts[k]).hi)
        groups.append(winner)
        for k, q in enumerate(contacts):
            if k != winner:
                win = contacts[winner]
                gap = TWO*((win[0]-q[0])*p[0]+(win[1]-q[1])*p[1])
                need(gap.lo > 0, f"{label} strict owner {i},{winner} vs {k}")
                gaps.append((gap, i, k))
    lengths = [(d2(points[i], points[j]), i, j)
               for i, j in combinations(range(len(points)), 2) if groups[i] == groups[j]]
    b, i, k = min(gaps, key=lambda v: v[0].lo)
    a, j, l = max(lengths, key=lambda v: v[0].hi)
    min_gap = I(b.lo, min(v.hi for v, _, _ in gaps))
    max_length = I(max(v.lo for v, _, _ in lengths), a.hi).sqrt()
    need(all(b.hi < v.lo for v, m, n in gaps if (m, n) != (i, k)), "unique gap index")
    need(all(a.lo > v.hi for v, m, n in lengths if (m, n) != (j, l)), "unique length pair")
    need(F(max_length.hi, GRID) < TARGET, f"{label} owner diameter < .9999")
    need(groups[-3:] == [0, 1, 2], f"{label} contact owners")
    print(f"{label}: sizes {[groups.count(k) for k in range(3)]}; {len(lengths)} pairs")
    print(f"  squared-score gap {digits(min_gap)} (site {i}, owner {groups[i]}, runner-up {k})")
    print(f"  max owner length {digits(max_length)} (pair {j},{l}, owner {groups[j]})")
    return groups


def main() -> None:
    source = Path(__file__).parent.parent / "arcunit" / "witness.json"
    row: Witness = json.loads(source.read_text(), parse_float=F, parse_int=F)
    pre, post, contacts = geometry(row)
    print("PASS: normalized unit obstruction geometry, ball, gate and window cover")
    need(owners(pre, contacts, "pre") == owners(post, contacts, "normalized"),
         "unchanged owners")
    print("PASS: all 51 owners preserved and all within-owner lengths < .9999")


if __name__ == "__main__":
    main()
