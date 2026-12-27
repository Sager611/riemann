#!/usr/bin/env python3
"""Rational derivative and polynomial certificate for the cell inequality."""

from fractions import Fraction as Q
from itertools import product
from math import comb
from sys import stdout


class _RejectedError(ArithmeticError):
    """Inequality not certified."""


def _require(*, ok: bool) -> None:
    if not ok:
        raise _RejectedError


_LEFT = Q(1, 6)
_RIGHT = Q(".187")
_T = Q("1.9999")
_K = Q("5.001")


def _polynomial(g: Q, k: Q, t: Q) -> tuple[Q, ...]:
    # G(q): ascending powers in q
    a = 1 - k * g
    b = (1 + g) / 2
    z = [b * b, -b / 2, Q(1, 16)]
    coeff = [a * g * t * t, -2 * a * g * t, a * g, Q(0), Q(0)]
    for i, zi in enumerate(z):
        coeff[i] += 2 * t * zi
        coeff[i + 1] -= 2 * (2 * k * g - 1) * zi
        for j, zj in enumerate(z):
            coeff[i + j] -= 4 * k * zi * zj
    # q=(lo+hi*s)/(1+s), homogeneous degree four
    lo, hi = t / 2, Q(5, 3)
    result = [Q(0)] * 5
    for degree, c in enumerate(coeff):
        for i, j in product(range(degree + 1), range(5 - degree)):
            result[i + j] += (
                c * comb(degree, i) * lo ** (degree - i) * hi**i * comb(4 - degree, j)
            )
    return tuple(result)


def _derivative() -> None:
    # At minimum and maximum g
    low = (_K + 20 * (_RIGHT - _LEFT)) * _LEFT
    high = _K * _RIGHT
    speed = _K - 20 * _RIGHT
    _require(ok=speed > 0 and Q(".90") < low < high < 1)
    _require(ok=1 - 2 * low + 20 * _RIGHT**2 < 0)
    z = Q(".344")
    _require(ok=0 < (1 + _LEFT - Q(5, 6)) / 2 < (1 + _RIGHT - _T / 4) / 2 < z)
    _require(ok=_T * speed + 2 * z * min(Q(0), _K - 20 * z) > 0)
    _require(ok=(1 - _RIGHT) / 2 == Q(813, 2000) > Q(2, 5))
    _require(ok=Q(5, 12) - Q(813, 2000) == Q(61, 6000) > Q(".01"))
    _require(ok=Q(5, 3) < _T < Q(2))


def _priority() -> None:
    # A nonconvex second part at Jung.
    g = _LEFT
    k = _K + 20 * (_RIGHT - g)
    for j in (Q(0), Q(1, 20), -Q(1, 20)):
        v = Q(".08075")
        h = (Q(".177"), Q(0), v + j, v - j, v, v)
        p = sum(h, Q(0))
        u = sum((x * x for x in h), Q(0)) - g * p * p
        b = (1 + g - u) / 2
        size = b + g * p
        _require(ok=u < Q(".021") and min(h) == 0 and max(h) < size)
        d = p - u / b
        cap = (k - 5) * size / 2 + (1 - k * g) * (d - g * d * d / (2 * size))
        _require(ok=cap > Q(".178") if not j else 0 < cap < Q(".177"))


def _validate(g: Q, k: Q, t: Q) -> tuple[Q, ...]:
    coefficients = _polynomial(g, k, t)
    _require(ok=min(coefficients) > 0)
    return coefficients


if __name__ == "__main__":
    _derivative()
    _priority()
    valid = _validate(_RIGHT, _K, _T)
    claim = map(Q, (".00015", ".12", ".19", ".09", ".016"))
    _require(ok=all(x > y for x, y in zip(valid, claim, strict=True)))
    _require(ok=_polynomial(_RIGHT, Q("5.0018"), _T)[0] > 0)
    stdout.write(f"gap coefficients {valid}\n")
    for args in (
        (Q(".1871"), Q(5), _T),
        (_RIGHT, Q("5.002"), _T),
        (_RIGHT, _K, Q("1.99")),
    ):
        try:
            _validate(*args)
        except _RejectedError:
            continue
        raise RuntimeError(args)
    stdout.write(
        "arithmetic, derivative, nonconvexity passed; three controls rejected\n",
    )
