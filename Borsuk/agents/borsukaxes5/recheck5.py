#!/usr/bin/env python3
"""Independent 2+2+2 extreme triangle check by the distances of actual orbit sites."""

from fractions import Fraction
from itertools import pairwise
from sys import stdout

from check19 import Iv, S
from witness import SITES

Vec = tuple[Iv, ...]
N = 5
PLANE = 2
DEPTH = 25


def _number(t: Fraction | int) -> Iv:
    return Iv(int(t * S), int(t * S))


def _unit(a: Iv, b: Iv, c: Iv) -> Iv:
    return (_number(1) - a * a - b * b - c * c).sqrt()


def _endpoint(
    key: int,
    values: tuple[int, ...],
    slopes: tuple[int, ...],
    end: int,
    r: int,
) -> tuple[int, ...]:
    return tuple(
        a * S // 10**7 + (r - key) * (b - a) * S // (10**7 * (end - key))
        for a, b in zip(values, slopes, strict=True)
    )


def _direct(
    knot: tuple[int, ...],
    h: tuple[int, ...],
    p: int,
    q: int,
    goal: int,
) -> bool:
    zero = _number(0)
    one = _number(1)
    left = _endpoint(knot[0] * 10**7, knot[1:], h[1:], h[0] * 10**7, p)
    right = _endpoint(knot[0] * 10**7, knot[1:], h[1:], h[0] * 10**7, q)
    z, b, x, a, height, u, v, e = (
        Iv(min(i, j), max(i, j) + 1) for i, j in zip(left, right, strict=True)
    )
    m = Iv(2 * p, 2 * q).recip() - one
    t = (one - m * m).sqrt()
    y = m * (one - x) * t.recip()
    w = one - height * t * m.recip()
    c = ((one - z * z - b * b) * _number(Fraction(1, 2))).sqrt()
    d = _unit(x, y, a)
    g = _unit(w, height, zero)
    f = _unit(u, v, e)
    rays = [
        (-m, zero, t, zero, zero),
        (z, zero, b, c, c),
        (x, -y, a, zero, d),
        (w, -height, g, zero, zero),
        (-u, v, e, zero, f),
    ]
    # Only other has no cap or tight projection, W has no forced projection.
    if min((m + w).lo, (m - u).lo, (m + m * u - t * v).lo) < 0:
        return False
    # Each tuple is index-left, index-right, axis colour, reflect second.
    forced = [
        (1, 1, 0, False),
        (3, 3, 0, True),
        (2, 0, 2, False),
        (4, 1, 1, False),
        (4, 2, 0, False),
        (4, 3, 2, False),
    ]
    for i, j, group, swap in forced:
        site = rays[i]
        other = rays[j]
        if swap:
            other = (other[0], -other[1], other[2], other[4], other[3])
        low = 0
        for k in range(N):
            diff = (
                site[k] - other[k]
                if k < PLANE or k == group + 2
                else site[k] + other[k]
            )
            low += max(0, diff.lo, -diff.h) ** 2
        if p * low <= goal**2 * S:
            return False
    return True


def _range(lo: int, hi: int, target: int) -> int:
    todo = []
    for knot, r in pairwise(SITES):
        if max(lo, knot[0]) < min(hi, r[0]):
            todo.append((knot, r, max(lo, knot[0]) * 10**7, min(hi, r[0]) * 10**7, 0))
    leaves = covered = 0
    while todo:
        knot, r, a, b, d = todo.pop()
        if _direct(knot, r, a, b, target):
            leaves += 1
            covered += b - a
        else:
            if d >= DEPTH:
                raise ArithmeticError
            mid = (a + b) // 2
            todo.extend(((knot, r, a, mid, d + 1), (knot, r, mid, b, d + 1)))
    if covered != (hi - lo) * 10**7:
        raise ArithmeticError
    return leaves


if __name__ == "__main__":
    for start, bound in ((29553, 99), (30500, 100)):
        count = _range(start, 31000, S * bound // 100)
        stdout.write(f"direct {start}..31000 at {bound / 100}: {count} leaves\n")
    for start, bound in ((29500, 99), (30000, 100)):
        try:
            _range(start, 31000, S * bound // 100)
        except ArithmeticError:
            continue
        raise RuntimeError(start)
    stdout.write("two altered starting radii rejected\n")
