"""Exact outward-rounded replay of the decimal witness; standard library only."""
from __future__ import annotations

import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from typing import TypedDict

Q = 10**26


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    @staticmethod
    def from_q(x: F | int) -> I:
        n, d = x.numerator*Q, x.denominator
        return I(n//d, -(-n//d))

    def __add__(self, y: I) -> I:
        return I(self.lo+y.lo, self.hi+y.hi)

    def __neg__(self) -> I:
        return I(-self.hi, -self.lo)

    def __sub__(self, y: I) -> I:
        return self + -y

    def __mul__(self, y: I) -> I:
        p = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(p)//Q, -(-max(p)//Q))

    def sqrt(self) -> I:
        assert self.lo >= 0
        return I(isqrt(self.lo*Q), isqrt(self.hi*Q)+1)


def arctan(inv: int) -> I:
    total = sum((F((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(32)), F(0))
    err = F(1, 65*inv**65)
    return I(I.from_q(total-err).lo, I.from_q(total+err).hi)


PI = I.from_q(16)*arctan(5)-I.from_q(4)*arctan(239)


def trig(deg: F, odd: int) -> I:
    x = I.from_q(deg/180)*PI
    assert max(abs(x.lo), abs(x.hi)) < 7*Q
    xx = -(x*x)
    term = x if odd else I.from_q(1)
    val = term
    for degree in range(2+odd, 96, 2):
        term = term*xx*I.from_q(F(1, degree*(degree-1)))
        val += term
    assert Q*7**96 < factorial(96)
    return I(val.lo-1, val.hi+1)


Point = tuple[I, I, I, I]


class Witness(TypedDict):
    r: F
    g: F
    width: F
    mode: str
    sites: list[list[F]]


def d2(p: Point, q: Point) -> I:
    total = I.from_q(0)
    for x, y in zip(p, q, strict=True):
        z = x-y
        total += z*z
    return total


def check(row: Witness) -> None:
    r, g, w, sites = row["r"], row["g"], row["width"], row["sites"]
    assert row["mode"] == "buffered"
    assert (r, g, w) == (F(".322"), F(".300"), F("120.04"))
    assert len(sites) == 48
    a, b = [v[3] for v in sites[::2]], [v[3] for v in sites[1::2]]
    seam = F(".00001")
    assert min(w-b[0], a[-1]-240) >= seam
    assert min(w+x-y for x, y in zip(a[:-1], b[1:], strict=True)) >= seam
    assert min(y-x for x, y in zip(a[:-1], a[1:], strict=True)) >= seam
    assert all(seam <= y-x <= w-seam for x, y in zip(a, b, strict=True))

    c = 1-F(1, 2)/r
    assert -1 < c < 0 and 4*r*(1-c*c) < 1 and 2*r*(1-c) == 1
    zero = I.from_q(0)
    rad, s = I.from_q(r).sqrt(), I.from_q(1-c*c).sqrt()
    p: list[Point] = [(rad, zero, zero, zero), (rad*I.from_q(c), rad*s, zero, zero),
                      (rad*I.from_q(2*c*c-1), rad*s*I.from_q(2*c), zero, zero)]
    pts: list[Point] = []
    for x, y, h, t in sites:
        assert x*x+y*y+h*h <= r-F(".000001")
        assert h >= g+F(".00001")
        height = I.from_q(h)
        pts.append((I.from_q(x), I.from_q(y), height*trig(t, 0), height*trig(t, 1)))
    assert all(F(d2(x, y).lo, Q) >= F(".99992019")**2
               for x, y in zip(pts[::2], pts[1::2], strict=True))
    assert all(F(d2(x, y).hi, Q) <= F(".99998981")**2 for x, y in combinations(pts, 2))
    assert all(F(d2(x, y).hi, Q) <= F(".99998981")**2 for x in pts for y in p)
    print("Certified: 24 pairs cover [0,240], all designated lengths >= .99992019,"
          " all distances involving a site <= .99998981.")


if __name__ == "__main__":
    row: Witness = json.loads(Path(__file__).with_name("witness.json").read_text(), parse_float=F)
    check(row)
