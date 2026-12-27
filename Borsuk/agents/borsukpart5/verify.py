#!/usr/bin/env python3
"""Independent closed-rectangle proof on (g,q); all arithmetic rational."""

from fractions import Fraction
from sys import stdout


class _UnprovedError(ArithmeticError):
    """Unverified constraints or uncovered rectangle."""


_DEPTH = 25
_GOAL = Fraction(19999, 10000)
_START = Fraction(187, 1000)
_STANDARD = Fraction(1, 2000)


def _cost(g: Fraction, bias: Fraction) -> Fraction:
    return 5 + 2 * (bias + 10 * (_START - g))


def _prove(right: Fraction, bias: Fraction, t: Fraction) -> tuple[int, int]:
    lo = Fraction(1, 6)
    hi = Fraction(5, 3)
    if right < lo or _cost(right, bias) < Fraction(5) or t <= hi or t >= Fraction(2):
        raise _UnprovedError
    todo = [(lo, right, t / 2, hi, 0)]
    depth = leaves = 0
    while todo:
        g0, g1, q0, q1, d = todo.pop()
        k = _cost(g0, bias)
        a = 1 - k * g1
        # The mixed terms contribute at least q0; no polynomial expansion.
        b = ((1 + g1 - q0 / 2) / 2) ** 2
        if a > 0 and q1 + 2 * k * b - 2 * a * (q0 + g0 * (t - q1) ** 2 / (4 * b)) < t:
            leaves += 1
            depth = max(depth, d)
            continue
        if d >= _DEPTH:
            raise _UnprovedError
        if (g1 - g0) * 20 > q1 - q0:
            s = (g0 + g1) / 2
            todo.extend(((g0, s, q0, q1, d + 1), (s, g1, q0, q1, d + 1)))
        else:
            s = (q0 + q1) / 2
            todo.extend(((g0, g1, q0, s, d + 1), (g0, g1, s, q1, d + 1)))
    return leaves, depth


def _labels(ids: frozenset[int]) -> None:
    # Each contact has exactly one eligible label. Test all six at Jung.
    g = Fraction(1, 6)
    k = _cost(g, _STANDARD)
    for i in range(6):
        h = [Fraction(int(i != j)) for j in range(6)]
        u = 1 - g
        b = g
        size = b + g * sum(h)
        d = sum(h) - u / b
        cap = (k - 5) * size / 2 + (1 - k * g) * d * (1 - g * d / (2 * size))
        if {j for j in ids if h[j] <= cap} != {i}:
            raise _UnprovedError


if __name__ == "__main__":
    _labels(frozenset(range(6)))
    counts = _prove(_START, _STANDARD, _GOAL)
    stdout.write(f"entire rectangle (leaves, depth): {counts}\n")
    for test in (
        lambda: _prove(Fraction(1871, 10000), Fraction(1, 1000), _GOAL),
        lambda: _prove(_START, Fraction(1, 1000), _GOAL),
        lambda: _prove(_START, _STANDARD, Fraction(199, 100)),
        lambda: _labels(frozenset(range(5))),
    ):
        try:
            test()
        except _UnprovedError:
            continue
        raise RuntimeError(test)
    stdout.write("three parameter changes and one missing label rejected\n")
