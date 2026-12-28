#!/usr/bin/env python3
"""Five-site obstruction, rational interval verification; no SAT libraries."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import pairwise
from math import isqrt
from sys import stdout


class _RejectedError(ArithmeticError):
    """Inequality not certified."""


_SCALE = 10**14
SITES = (
    (29500, 2381084, 3374017, 7380710, 2030787, 9107494, 3366330, 4880456, 4770120),
    (29553, 2387900, 3374357, 7351435, 2072045, 9105583, 3359562, 4905669, 4747420),
    (29570, 2389972, 3374579, 7341844, 2085280, 9104957, 3357082, 4913885, 4740113),
    (29600, 2393494, 3375106, 7324675, 2108641, 9103837, 3352335, 4928529, 4727183),
    (29800, 2412359, 3383104, 7202019, 2264859, 9095885, 3308396, 5030468, 4639711),
    (30000, 2422479, 3399292, 7064155, 2422796, 9087156, 3242208, 5138471, 4549560),
    (30200, 2422427, 3424421, 6909697, 2583610, 9077731, 3152312, 5250430, 4456210),
    (30400, 2410144, 3459517, 6737265, 2748318, 9067687, 3036989, 5364046, 4359290),
    (30600, 2382758, 3505895, 6545561, 2917762, 9057106, 2894290, 5476796, 4258542),
    (30800, 2336293, 3565155, 6333402, 3092619, 9046071, 2721982, 5585927, 4153712),
    (31000, 2265148, 3639201, 6099627, 3273501, 9034673, 2517310, 5688461, 4044327),
    (32000, 829116, 4328052, 4435889, 4379451, 8976666, 623523, 5934548, 3254843),
)


def _root(x: Q) -> Q:
    if x < 0:
        raise _RejectedError
    return Q(isqrt(_SCALE**2 * x.numerator // x.denominator), _SCALE)


@dataclass(frozen=True)
class Bounds:
    """Closed rational enclosure."""

    lo: Q
    hi: Q

    def __neg__(self) -> Bounds:
        """Apply the operation with outward bounds."""
        return Bounds(-self.hi, -self.lo)

    def __add__(self, other: Bounds) -> Bounds:
        """Apply the operation with outward bounds."""
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: Bounds) -> Bounds:
        """Apply the operation with outward bounds."""
        return self + (-other)

    def __mul__(self, other: Bounds) -> Bounds:
        """Apply the operation with outward bounds."""
        p = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Bounds(min(p), max(p))

    def __truediv__(self, other: Bounds) -> Bounds:
        """Apply the operation with outward bounds."""
        if other.lo <= 0:
            raise _RejectedError
        return self * Bounds(1 / other.hi, 1 / other.lo)

    def root(self) -> Bounds:
        """Outward root bounds."""
        return Bounds(_root(self.lo), _root(self.hi) + Q(1, _SCALE))


def point(x: Q | int) -> Bounds:
    """Embed a rational."""
    return Bounds(Q(x), Q(x))


def interpolate(r: Q) -> tuple[Q, ...]:
    """Linear interpolation between consecutive fixed rows."""
    for left, right in pairwise(SITES):
        if left[0] <= r * 10**5 <= right[0]:
            t = (r * 10**5 - left[0]) / (right[0] - left[0])
            return tuple(
                (a + (b - a) * t) / 10**7
                for a, b in zip(left[1:], right[1:], strict=True)
            )
    raise _RejectedError


def _box(r: Bounds, target: Q) -> bool:
    if any(r.lo * 10**5 < row[0] < r.hi * 10**5 for row in SITES):
        raise _RejectedError
    c0, c1 = interpolate(r.lo), interpolate(r.hi)
    z, b, x, a, h, u, v, e = (
        Bounds(min(i, j), max(i, j)) for i, j in zip(c0, c1, strict=True)
    )
    m = point(1) / (point(2) * r) - point(1)
    p = (point(1) - m * m).root()
    y = m * (point(1) - x) / p
    w = point(1) - p * h / m
    c = ((point(1) - z * z - b * b) / point(2)).root()
    d = (point(1) - x * x - y * y - a * a).root()
    f = (point(1) - u * u - v * v - e * e).root()
    g = (point(1) - w * w - h * h).root()
    if min((m + w).lo, (m - u).lo, (m + m * u - p * v).lo) < 0:
        return False
    scores = (
        point(4) * c * c - point(1),
        point(2) * h * h - point(1),
        m * x + p * a,
        z * u + b * e + c * f,
        x * u + y * v - a * e + d * f,
        w * u + h * v + g * e,
    )
    return 2 * r.lo * (1 + min(s.lo for s in scores)) > target**2


def _certificate(start: int, end: int, target: Q) -> int:
    todo = []
    for a, b in pairwise(SITES):
        left, right = max(start, a[0]), min(end, b[0])
        if left < right:
            todo.append(Bounds(Q(left, 10**5), Q(right, 10**5)))
    if sum(r.hi - r.lo for r in todo) != Q(end - start, 10**5):
        raise _RejectedError
    n = 0
    while todo:
        r = todo.pop()
        if _box(r, target):
            n += 1
            continue
        if r.hi - r.lo < Q("1e-10"):
            raise _RejectedError
        mid = (r.lo + r.hi) / 2
        todo.extend((Bounds(r.lo, mid), Bounds(mid, r.hi)))
    return n


if __name__ == "__main__":
    for i, test in (
        (29500, ".989327"),
        (30000, ".995448"),
        (31000, "1.006058"),
        (32000, "1.015593"),
    ):
        if not _box(point(Q(i, 10**5)), Q(test)):
            raise _RejectedError(i)
    for begin, end, limit in ((29553, 31000, Q(".99")), (30500, 31000, Q(1))):
        stdout.write(
            f"{begin} to {end}, T>{limit}: {_certificate(begin, end, limit)} leaves\n",
        )
    for start in (29500, 29552):
        try:
            _certificate(start, 29600, Q(".99"))
        except _RejectedError:
            continue
        raise RuntimeError(start)
    stdout.write("two failed extensions rejected\n")
