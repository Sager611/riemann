"""Exact constants for same-owner arcs and a rigid actual-list pentagon."""

# ruff: noqa: INP001
from fractions import Fraction
from itertools import combinations, product
from math import factorial
from sys import stdout

from check import R0, R1, T2, _need
from selective import SCALE, Row, _dist2, _orbit, _sq

EPS = 1 - T2
RA = Fraction(1649, 5000)
S = Fraction(821, 2500)
LO = Fraction(49, 500)
HI = Fraction(8, 25)
STEP = Fraction(8, 125)
MU = Fraction(82, 125)
W = Fraction(6, 25)


def _atan(x: Fraction) -> tuple[Fraction, Fraction]:
    # 12 terms: even truncation below; next positive term gives upper bound.
    lo = sum(((-1)**k * x**(2*k+1) / (2*k+1) for k in range(12)), Fraction(0))
    return lo, lo + x**25 / 25


def _cos(deg: Fraction) -> tuple[Fraction, Fraction]:
    a, b = _atan(Fraction(1, 5))
    c, d = _atan(Fraction(1, 239))
    low, high = (16*a - 4*d) * deg/180, (16*b - 4*c) * deg/180

    def poly(x: Fraction) -> Fraction:
        terms = ((-1)**k * x**(2*k) / factorial(2*k) for k in range(10))
        return sum(terms, Fraction(0))

    error = high**20 / factorial(20)
    return poly(high) - error, poly(low) + error


def _arc_checks() -> None:
    _need(1 / (3 + 16 * EPS) > RA, "bad pair radius")
    _need(RA - Fraction(2, 3) * EPS > S and 2 * EPS < STEP**2, "shell and W lengths")
    _need(_cos(Fraction(1189, 10))[0] > -Fraction(1, 2) + 8 * EPS, "b angle")
    _need(_cos(Fraction(122))[1] < 1 - 1 / (2 * RA), "W cone width")
    _need(_cos(Fraction(118))[0] > -Fraction(1, 2) + EPS / (2 * HI * (HI - STEP)),
          "angle when a W length is high")
    _need(_cos(Fraction(170))[1] < -Fraction(49, 50), "opposing contact angle")
    _need((Fraction(49, 50) * HI)**2 * RA > ((1 - RA - S) / 2)**2, "W length cap")
    _need(_cos(Fraction(113))[0] > -Fraction(1, 2) + EPS / (2 * LO**2), "high angle")
    _need(_cos(Fraction(104))[1] < -W and _cos(Fraction(131))[1] < -MU, "cross angles")
    need = Fraction(1, 2) - S
    _need(need < MU * (S - (LO + STEP)**2) - (LO + STEP)**2, "low cross bound")
    for a, b in product((LO, HI), repeat=2):
        _need(MU**2 * (S - a*a) * (S - b*b) > max(0, need - W*a*b)**2,
              "high cross bound")
    period = 120
    _need(3 * 3 * Fraction(132, 10) < period, "orientation measure")
    _need(R0 - Fraction(1, 16) > Fraction(1, 25)**2, "small-W support monotonicity")
    _need(Fraction(21, 40)**2 > R1 - Fraction(1, 16), "exterior W bound")
    _need(Fraction(26, 45)**2 > R1, "patch depth bound")
    _need(2 * (R1 + Fraction(21, 40*25) + Fraction(26, 45*4)) < T2, "full list")
    stdout.write("Uniform same-owner arcs and small-W full lists: exact constants OK\n")


PENTAGON = (
    (91041080, 0), (78123240, 99980000), (-42758280, 61791040),
    (-104549320, -61791040), (-21856760, -99980000),
)


def _pentagon(exterior_w: int = 87728373) -> None:
    contacts = _orbit((SCALE, 0, 0, 0))
    patch: tuple[Row, ...] = tuple((34641016, 0, x, y) for x, y in PENTAGON)
    ext_w = _orbit((exterior_w, 0, 0, 0))[1:]
    exterior: tuple[Row, ...] = contacts + tuple(
        (a, b, -19*x//40, -19*y//40)
        for (a, b, _, _), (x, y) in product(ext_w, PENTAGON)
    )
    pts = exterior + patch
    den = 3 * SCALE**2
    _need(len(set(pts)) == len(pts), "distinct points")
    _need(all(_sq(a, b) + _sq(c, d) <= den * R1 for a, b, c, d in pts), "ball")
    _need(all(_dist2(p, q) <= den for p, q in combinations(pts, 2)), "diameter")
    _need(_dist2(contacts[0], contacts[1]) == den, "unit contacts")
    _need(all(16 * _sq(c, d) <= den for _, _, c, d in exterior), "exterior depth")
    _need(all(16 * _sq(c, d) > den for _, _, c, d in patch), "patch depth")

    def owner(p: Row) -> int:
        ds = [_dist2(p, q) for q in contacts]
        _need(ds.count(min(ds)) == 1, "unique owner")
        return ds.index(min(ds))

    frozen = tuple(owner(p) for p in exterior)
    for i, j in combinations(range(len(exterior)), 2):
        _need(frozen[i] != frozen[j] or _dist2(exterior[i], exterior[j]) < den*T2,
              "proper frozen colours")
    for p in patch:
        unavailable = {c for e, c in zip(exterior, frozen, strict=True)
                       if _dist2(e, p) >= den*T2}
        _need(owner(p) == 0 and unavailable == {1, 2}, "actual list is {0,3,4}")
    for i, j in combinations(range(len(patch)), 2):
        diagonal = j - i in (2, 3)
        _need((_dist2(patch[i], patch[j]) >= den*T2) == diagonal, "induced cycle")
    stdout.write("18 exact points: actual {0,3,4} list induces C5, not bipartite\n")


if __name__ == "__main__":
    _pentagon()
    _arc_checks()
