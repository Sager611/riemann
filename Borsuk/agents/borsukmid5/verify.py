#!/usr/bin/env python3
"""Second certificate. Direct radical bounds and concavity in projection lengths."""

from fractions import Fraction as R
from itertools import product
from math import isqrt
from sys import stdout


class _UnprovedError(ArithmeticError):
    """Failed depth or coverage check."""


_SCALE = 10**14
_RADIUS = R(".295")
_DISTANCE = R(".999999")
_LAMBDA = R(".992")
_M = _DISTANCE**2 / (2 * _RADIUS) - 1
_TOP = R(".707107")
_EXTRA = (1 - _DISTANCE**2) / (2 * _RADIUS * _LAMBDA**2)
_MAX_DEPTH = 24


def _root(x: R) -> R:
    return R(isqrt(_SCALE**2 * x.numerator // x.denominator), _SCALE)


def _coeff(angle: R) -> tuple[R, R]:
    sine = odd = angle
    cosine = even = R(1)
    for i in range(1, 8):
        odd *= -(angle**2) / (2 * i * (2 * i + 1))
        even *= -(angle**2) / (2 * i * (2 * i - 1))
        sine += odd
        cosine += even
    return _root(R(1, 2)) * (sine + cosine), _root(R(2)) * sine


def _limits(lo: R, hi: R, k: int) -> tuple[R, R, R] | None:
    small = _root(2 * (_M**2 - k * hi**2))
    large = _root(2 * (_TOP**2 - k * hi**2))
    # For all projection lengths the main deviation is at most this.
    cap = 1 - 2 * _M**2 + (k - 2) * hi**2 - 2 * lo * small
    if cap < 0:
        return None
    return small, large, _root(cap) + R(1, _SCALE)


def _certify(start: R, end: R, margin: R) -> tuple[int, int]:
    if not (
        0 < start < end < R("1.57079")
        and R(1, 2) < _TOP**2
        and _LAMBDA**2 + 1 + 2 * _LAMBDA * _TOP < _DISTANCE**2 / _RADIUS
    ):
        raise _UnprovedError
    coeffs = (_coeff(start), _coeff(end))
    todo = [(R(0), R(0), R(".019"), 0)]
    count, depth = 0, 0
    while todo:
        a, b, step, level = todo.pop()
        x, y = a + step, b + step
        left, right = _limits(a, x, 8), _limits(b, y, 3)
        if left is None or right is None:
            count += 1
            continue
        error = left[2] * _root(R(3)) * y + right[2] * _root(R(8)) * x
        error += (left[2] * y + right[2] * x) / _SCALE
        enough = True
        for (k, d), i, j in product(coeffs, range(2), range(2)):
            u, v = left[i], right[j]
            lower = k * (u * v - 2 * x * y) + d * (u * b + v * a + 2 * a * b) - error
            need = _M + (i + j) * (_TOP - _M) / _LAMBDA + _EXTRA
            if lower <= need + margin:
                enough = False
                break
        if enough:
            count += 1
            continue
        if level >= _MAX_DEPTH:
            raise _UnprovedError
        half = step / 2
        depth = max(depth, level + 1)
        for i, j in product(range(2), repeat=2):
            todo.append((a + i * half, b + j * half, half, level + 1))
    return count, depth


if __name__ == "__main__":
    result = _certify(R(".0349"), R("1.545"), R(".0002"))
    stdout.write(f"nonlinear certificate (leaves, depth): {result}\n")
    for first, last in ((".02617", "1.545"), (".0349", "1.57")):
        try:
            _certify(R(first), R(last), R(0))
        except _UnprovedError:
            continue
        raise RuntimeError((first, last))
    stdout.write("two phase extensions rejected\n")
