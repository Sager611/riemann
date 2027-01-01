"""Standard-library exact replay; checks remain active under python -O."""
from __future__ import annotations

import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from typing import TypedDict

Q = 10**26


def check(ok: bool, label: str) -> None:
    if not ok:
        raise SystemExit(f"FAILED: {label}")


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
        check(self.lo >= 0, "square root domain")
        return I(isqrt(self.lo*Q), isqrt(self.hi*Q)+1)


def arctan(inv: int) -> I:
    total = sum((F((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(32)), F(0))
    err = F(1, 65*inv**65)
    return I(I.from_q(total-err).lo, I.from_q(total+err).hi)


PI = I.from_q(16)*arctan(5)-I.from_q(4)*arctan(239)


def trig(deg: F, odd: int) -> I:
    x = I.from_q(deg/180)*PI
    check(max(abs(x.lo), abs(x.hi)) < 7*Q, "trig argument range")
    xx = -(x*x)
    term = x if odd else I.from_q(1)
    val = term
    for degree in range(2+odd, 96, 2):
        term = term*xx*I.from_q(F(1, degree*(degree-1)))
        val += term
    check(Q*7**96 < factorial(96), "Taylor remainder")
    return I(val.lo-1, val.hi+1)


Point = tuple[I, I, I, I]


class Witness(TypedDict):
    r: F
    g: F
    width: F
    sites: list[list[F]]


def d2(p: Point, q: Point) -> I:
    total = I.from_q(0)
    for x, y in zip(p, q, strict=True):
        z = x-y
        total += z*z
    return total


def replay(row: Witness) -> None:
    r, g, w, sites = row["r"], row["g"], row["width"], row["sites"]
    check((r, g, w) == (F(".322"), F(".300"), F("120.04")), "cell")
    check(len(sites) == 48 and all(len(v) == 4 for v in sites), "24 pairs")

    delta = F("1e-12")
    pad = F("1.2e-7")
    alpha = 400*delta
    check(r < F(".6")**2, "norm upper bound")
    check(delta/g < F(1, 2) and PI.lo > 3*Q, "angular perturbation bound")
    check(pad-max(2*delta, 2*F(".6")*delta+delta**2, 2*alpha) > F("1e-7"),
          "normalized clearance")

    a, b = [v[3] for v in sites[::2]], [v[3] for v in sites[1::2]]
    check(w-b[0] > pad and a[-1]-240 > pad, "cover endpoints")
    check(all(w+x-y > pad for x, y in zip(a[:-1], b[1:], strict=True)), "cover overlap")
    check(all(y-x > pad for x, y in zip(a[:-1], a[1:], strict=True)), "start order")
    check(all(pad < y-x < w-pad for x, y in zip(a, b, strict=True)), "pair windows")

    c = 1-F(1, 2)/r
    check(-1 < c < 0 and 4*r*(1-c*c) < 1 and 2*r*(1-c) == 1, "contact triangle")
    zero = I.from_q(0)
    rad, s = I.from_q(r).sqrt(), I.from_q(1-c*c).sqrt()
    p: list[Point] = [(rad, zero, zero, zero), (rad*I.from_q(c), rad*s, zero, zero),
                      (rad*I.from_q(2*c*c-1), rad*s*I.from_q(2*c), zero, zero)]
    pts: list[Point] = []
    for i, (x, y, h, t) in enumerate(sites):
        check(x*x+y*y+h*h < r-pad and h > g+pad, f"ball and gate {i}")
        height = I.from_q(h)
        pts.append((I.from_q(x), I.from_q(y), height*trig(t, 0), height*trig(t, 1)))

    for i, (x, y) in enumerate(zip(pts[::2], pts[1::2], strict=True)):
        interval = d2(x, y)
        check((1-2*delta)**2 < F(interval.lo, Q) <= F(interval.hi, Q) < (1+2*delta)**2,
              f"normalization displacement {i}")
    cap = (1-pad)**2
    for (i, x), (j, y) in combinations(enumerate(pts), 2):
        if i % 2 == 0 and j == i+1:
            continue
        check(F(d2(x, y).hi, Q) < cap, f"cross distance {i},{j}")
    for i, x in enumerate(pts):
        for j, y in enumerate(p):
            check(F(d2(x, y).hi, Q) < cap, f"site-contact distance {i},{j}")
    print("Certified: 24 exact unit pairs after midpoint normalization; their starts")
    print("cover [0,240] at width 120.04 with strict slack, and the body has diameter 1.")


if __name__ == "__main__":
    row: Witness = json.loads(Path(__file__).with_name("witness.json").read_text(),
                              parse_float=F, parse_int=F)
    replay(row)
