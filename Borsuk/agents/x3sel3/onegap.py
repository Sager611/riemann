"""Exact lower-row exclusion of near far edges over wide contact gaps."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import pairwise
from math import comb
from sys import stdout

from chords import require


def _min_bernstein(p: tuple[Q, ...], a: Q, b: Q) -> Q:
    n = len(p) - 1
    power = tuple(
        (b - a) ** j * sum(p[k] * comb(k, j) * a ** (k - j) for k in range(j, n + 1))
        for j in range(n + 1)
    )
    return min(sum(power[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
               for i in range(n + 1))


def _poly_mul(a: tuple[Q, ...], b: tuple[Q, ...]) -> tuple[Q, ...]:
    return tuple(
        sum((a[j] * b[k - j] for j in range(len(a)) if 0 <= k - j < len(b)), Q(0))
        for k in range(len(a) + len(b) - 1)
    )


def _check(*, mutate: bool) -> None:
    low, high, h = Q(1521, 5000), Q(329, 1000), Q(1, 16)
    ts = Q(998001, 1000000)
    pi_lo, pi_hi = Q(333, 106), Q(22, 7)
    # The optional mutant uses g=113 degrees instead of g=114.
    g = 113 if mutate else 114
    x, y = (g - 90) * pi_lo / 180, (g - 90) * pi_hi / 180
    c_lo = -y + x**3 / 6 - y**5 / 120
    c_hi = -x + y**3 / 6
    s_hi = 1 - x**2 / 2 + y**4 / 24
    cs = (Q(-407, 1000), Q(-406, 1000)) if not mutate else (c_lo, c_hi)
    sn = Q(457, 500) if not mutate else s_hi
    require(cs[0] <= c_lo <= c_hi <= cs[1] and s_hi <= sn, "trig enclosure")
    require(Q(1, 2)/low - 1 < 1 - (48*pi_hi/180)**2/2, "M below 132 degrees")
    require((1 - 2 * high)**2 > high * (high - h), "opposing cap tilt exceeds 30 degrees")
    # A<144° since cos(36°)=(1+sqrt5)/4 > 157/200.
    require((Q(157, 50)-1)**2 < Q(5), "opposing cap tilt below 54 degrees")
    require(4 * low * (1-h) > 1, "positive radical")
    k = Q(1), Q(-4), Q(4)
    l = Q(-1), 4 * (1-h)
    rad = _poly_mul(k, l) + (Q(0),)
    cuts = tuple(low + i * (high-low)/8 for i in range(9))
    for c in cs:
        p = 4*c, 4*(ts+h) - 8*c*(2-h), 8*(c-1)
        squared = _poly_mul(p, p)
        diff = tuple(a - 16 * sn**2 * b for a, b in zip(squared, rad, strict=True))
        require(_min_bernstein(p, low, high) > 0, "positive square operand")
        lower = min(_min_bernstein(diff, a, b) for a, b in pairwise(cuts))
        require(lower > 0, "symmetric near-pair maximum below T squared")
        stdout.write(f"c={c}: scaled polynomial floor > {int(lower * 10**6)}/10^6\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="test the 113-degree cap")
    _check(mutate=parser.parse_args().mutate)
