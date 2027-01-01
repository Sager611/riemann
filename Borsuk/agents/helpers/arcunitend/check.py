"""Outward-rounded endpoint replay. The recorded decimals are exact rationals."""
from __future__ import annotations

import json
import sys
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from typing import NotRequired, TypedDict

Q = 10**30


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
        p = (self.lo*y.lo, self.hi*y.lo, self.lo*y.hi, self.hi*y.hi)
        return I(min(p)//Q, -(-max(p)//Q))

    def sqrt(self) -> I:
        assert self.lo >= 0
        return I(isqrt(self.lo*Q), isqrt(self.hi*Q)+1)


def arctan(inv: int) -> I:
    s = sum((F((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(32)), F(0))
    e = F(1, 65*inv**65)
    return I(I.from_q(s-e).lo, I.from_q(s+e).hi)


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


Point = tuple[I, ...]


def d2(p: Point, q: Point) -> I:
    total = I.from_q(0)
    for x, y in zip(p, q, strict=True):
        z = x-y
        total += z*z
    return total


W, R, G = F("120.04"), F(1, 3), F(".285")
E = F(".00000001")
ZERO = I.from_q(0)


class Witness(TypedDict):
    target: str
    normalize: NotRequired[bool]
    omission_word: str
    partitions_deg: list[F]
    approx_bearings_deg: list[F]
    raw: list[list[F]]
    restart: F


def midpoint_normalize(a: Point, b: Point, target: F) -> tuple[Point, Point]:
    norm = d2(a, b).sqrt()
    assert norm.lo > 0
    reciprocal = I(I.from_q(F(Q, norm.hi)).lo, I.from_q(F(Q, norm.lo)).hi)
    scale = I.from_q(target)*reciprocal
    half = I.from_q(F(1, 2))
    center = tuple((x+y)*half for x, y in zip(a, b, strict=True))
    delta = tuple((x-y)*scale*half for x, y in zip(a, b, strict=True))
    return (tuple(x+y for x, y in zip(center, delta, strict=True)),
            tuple(x-y for x, y in zip(center, delta, strict=True)))


def angle_test(p: Point, t: F) -> None:
    a, b = (t-E)%360, (t+E)%360
    u, v = p[2:]
    assert (trig(a, 0)*v-trig(a, 1)*u).lo > 0
    assert (u*trig(b, 1)-v*trig(b, 0)).lo > 0


def check(row: Witness) -> None:
    target, word = F(row["target"]), row["omission_word"]
    assert 0 < target <= 1
    raw: list[Point] = [tuple(I.from_q(c) for c in point) for point in row["raw"]]
    assert len(raw) in (48, 64) and all(len(point) == 4 for point in raw)
    normalize = row.get("normalize", True)
    pts: list[Point] = []
    for a, b in zip(raw[::2], raw[1::2], strict=True):
        if normalize:
            pts.extend(midpoint_normalize(a, b, target))
        else:
            q = d2(a, b)
            assert target**2 <= F(q.lo, Q) <= F(q.hi, Q) < 1
            pts.extend((a, b))

    if normalize:
        displacement = max(F(d2(p, q).hi, Q) for p, q in zip(raw, pts, strict=True))
        assert displacement < F(1, 10**12)**2
    for p, q, t in zip(raw, pts, row["approx_bearings_deg"], strict=True):
        angle_test(p, t)
        angle_test(q, t)

    # These three contacts have norm²=1/3 and mutual distance 1 exactly.
    rad = I.from_q(R).sqrt()
    x = -I.from_q(F(1, 2))*rad
    y = I.from_q(F(1, 2))
    contacts = [(rad, ZERO, ZERO, ZERO), (x, y, ZERO, ZERO), (x, -y, ZERO, ZERO)]
    pairs = [F(d2(p, q).hi, Q) for (i, p), (j, q) in combinations(enumerate(pts), 2)
             if i//2 != j//2]
    pairs.extend(F(d2(p, q).hi, Q) for p in pts for q in contacts)
    cross_slack = 1-max(pairs)
    norm_slack = R-max(F(d2(p, (ZERO,)*4).hi, Q) for p in pts)
    height_slack = min(F((p[2]*p[2]+p[3]*p[3]).lo, Q) for p in pts)-G*G
    assert min(cross_slack, norm_slack, height_slack) > 0

    t = row["approx_bearings_deg"]
    a, b = t[::2], t[1::2]
    seam = [min(y-x, W+x-y)-2*E for x, y in zip(a, b, strict=True)]
    p = row["partitions_deg"]
    if not word:
        assert not p
        seam.extend((W-b[0]-E, a[-1]-240-E))
        seam.extend(y-x-2*E for x, y in zip(a[:-1], a[1:], strict=True))
        seam.extend(W+x-y-2*E for x, y in zip(a[:-1], b[1:], strict=True))
    else:
        assert len(a) == 2*len(word) and set(word) <= set("012")
        assert len(p) == len(word)+1 and p[0] == 0 and p[-1] == 120
        windows = [(p[j]+120*k, p[j+1]+120*k) for j, omit in enumerate(word)
                   for k in range(3) if k != int(omit)]
        assert all(x < y for x, y in zip(p[:-1], p[1:], strict=True))
        for aa, bb, (x, y) in zip(a, b, windows, strict=True):
            seam.extend((aa-y-E, W+x-bb-E))
    assert min(seam) > 0
    inequality = "=" if normalize else ">="
    print(f"Certified: {len(a)} designated lengths {inequality} {row['target']}; omission {word or '2 everywhere'}")
    for name, value in (("coverage degrees", min(seam)), ("cross squared distance", cross_slack),
                        ("squared norm", norm_slack), ("squared height", height_slack)):
        power = 10**15
        print(f"{name} slack at least {float(F(value*power//1, power)):.15f}")
    if normalize:
        print("Normalization moves each point <1e-12, changes bearings <2e-8 deg,"
              " and changes any distance by <2e-12.")


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("witness.json")
    row: Witness = json.loads(path.read_text(), parse_float=F, parse_int=F)
    check(row)
