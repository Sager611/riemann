#!/usr/bin/env python3
"""Rational endpoint, phase and cluster checks; includes rejection controls."""

from fractions import Fraction as Q
from itertools import product
from math import factorial
from sys import stdout


class _RejectedError(ArithmeticError):
    """A certificate inequality failed."""


def _need(*, ok: bool) -> None:
    if not ok:
        raise _RejectedError


_C = Q(".707106")
_M = Q(".69491")
_H = Q(".999999")
_R = Q(".295")
_L = Q(".992")
_SMALL = Q(".019")


def _endpoint(r: Q) -> None:
    top = Q(".70711")
    crit = _H**2 / (2 * r) - 1
    _need(ok=_C**2 < Q(1, 2) < top**2)
    _need(ok=_M < crit < Q(".69492") and Q(".933") < _M**2 / (1 - _M**2))
    for t, lim in enumerate((Q(2, 3), Q(1), Q(1), Q(3, 4)), 1):
        a = Q(6 - t, 5 - t)
        _need(ok=max(Q(k * (6 - k), 6) for k in range(t + 1)) == a * lim)
        if t in (2, 3):
            _need(ok=t * (t - 1) <= 4 * a)
            for x in (Q(0), Q(".8")):
                for j in range(t):
                    _need(ok=j + x**2 - (j + x) ** 2 / 6 < Q(".933") * a)
    _need(ok=_L**2 + 1 + 2 * _L * top < _H**2 / r)
    beta = Q(".037")
    _need(ok=1 - 2 * beta + 5 * beta**2 < Q(".933"))
    _need(ok=beta**2 / 2 < _SMALL**2 * Q("1.933"))
    _need(ok=Q(".979") ** 2 < 2 * _M**2 - 16 * _SMALL**2)
    _need(ok=1 - (1 - Q(".08") ** 2 / 2) ** 2 > 8 * _SMALL**2 / _M**2)
    _need(ok=2 - 2 * _M / top < Q(".19") ** 2)
    _need(ok=2 - 2 * Q(".979") < Q(".21") ** 2)
    for s, t in product((2, 3), repeat=2):
        j = min(s, t) - int(s == t)
        _need(ok=2 * max(0, 6 * j - s * t) ** 2 <= s * t * (6 - s) * (6 - t))
    _need(ok=2 - 2 * top > Q(".76") ** 2)
    extra = (1 - _H**2) / (2 * r * _L**2)
    _need(ok=Q(".69492") + 2 * (top - _M) * (1 / _L - 1) + extra < Q(".6952"))


def _line(k: int, cap: Q, slope: Q, drop: Q, root: Q) -> None:
    start = Q(".98275")
    base = Q(".979")
    _need(ok=start**2 < 2 * _M**2 and root**2 >= k)
    _need(ok=0 < cap < _SMALL and (k - 2) * _SMALL < base)
    _need(ok=1 - 2 * _M**2 + (k - 2) * cap**2 - 2 * base * cap < 0)
    _need(ok=2 * k * cap <= slope * (start + base))
    _need(ok=start - slope * cap > base)
    _need(ok=Q(".185") ** 2 > 1 - 2 * _M**2 and drop * _SMALL < Q(".185"))
    _need(ok=2 * base - (k - 2) * _SMALL >= 2 * Q(".185") * drop)


def _coeff(angle: Q, k: Q, d: Q) -> None:
    cosine = sum((-1) ** i * angle ** (2 * i) / factorial(2 * i) for i in range(6))
    sine = sum(
        (-1) ** i * angle ** (2 * i + 1) / factorial(2 * i + 1) for i in range(6)
    )
    _need(ok=k <= _C * (cosine + sine) and d <= 2 * _C * sine)
    _need(ok=k * Q(".979") * 2 * _C > 1)


def _bound(z: Q, w: Q, k: Q, d: Q) -> Q:
    x = Q(".98275") - Q(".152") * z
    y = Q(".98275") - Q(".055") * w
    u = Q(".185") - Q("4.98") * z
    v = Q(".185") - Q("5.2") * w
    return (
        k * (x * y - 2 * z * w)
        + d * (x * w + y * z + 2 * z * w)
        - Q("2.829") * z * v
        - Q("1.733") * w * u
    )


def _phases(h: Q, b: Q, target: Q) -> Q:
    lo, hi = Q("3.14159"), Q("3.14160")
    _need(ok=0 < 2 * h < b < lo / 2 and 5 * b > 2 * hi)
    _need(ok=60 * 3 * h < 2 * lo and 60 * (2 * hi - 4 * b) < 2 * lo)
    a, ap = Q(".01852"), Q(".01765")
    _line(8, a, Q(".152"), Q("4.98"), Q("2.829"))
    _line(3, ap, Q(".055"), Q("5.2"), Q("1.733"))
    values: list[Q] = []
    for angle, k, d in ((h, Q(".7313"), Q(".0493")), (b, Q(".725"), Q("1.4"))):
        _coeff(angle, k, d)
        values.extend(_bound(z, w, k, d) for z, w in product((Q(0), a), (Q(0), ap)))
    _need(ok=min(values) > target)
    return min(values)


def _other() -> None:
    # Fan table: enclose the radical at the crossing by rational endpoints.
    lower, upper = Q("3.60555127546"), Q("3.60555127547")
    _need(ok=lower**2 < Q(13) < upper**2)
    for r, first, second in (
        (Q(".2933"), 104693, 101367),
        (Q(".30"), 105882, 103280),
        (Q(".31"), 107633, 105998),
        (Q(".32"), 109355, 108570),
        (Q(".33"), 111050, 111015),
        (Q(1, 3), 111803, 111803),
    ):
        m = 1 / (2 * r) - 1
        for x in (lower, upper):
            squared = r * (4 - min(m * m, (8 - 2 * x) / 3))
            for val, printed in ((squared, first), (r * (4 - m * m), second)):
                _need(
                    ok=Q(2 * printed - 1, 200000) ** 2
                    < val
                    < Q(2 * printed + 1, 200000) ** 2,
                )
        _need(ok=r * (4 - m * m) > 1)
    _need(ok=(Q(".99") ** 2 - Q(1, 3)) / 3 == Q(19403, 90000))
    _need(ok=Q(".99") ** 2 / 2 - Q(1, 3) == Q(9403, 60000))


if __name__ == "__main__":
    _endpoint(_R)
    _other()
    value = _phases(Q(".0349"), Q("1.545"), Q(".6954"))
    stdout.write(f"eight corners: minimum {value}; endpoint, Haar, fan, sector pass\n")
    for test in (
        lambda: _endpoint(Q(".2951")),
        lambda: _phases(Q(".035"), Q("1.545"), Q(".6954")),
        lambda: _phases(Q(".0349"), Q("1.544"), Q(".6954")),
        lambda: _phases(Q(".0349"), Q("1.545"), Q(".6955")),
    ):
        try:
            test()
        except _RejectedError:
            continue
        raise RuntimeError(test)
    stdout.write("four controls rejected\n")
