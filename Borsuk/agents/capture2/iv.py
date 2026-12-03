"""Minimal outward-rounded interval arithmetic (agent ub). Pure Python, no dependencies.

Every operation rounds the lower end down and the upper end up by one ulp (math.nextafter), so the true real
result of the operation on any reals inside the operands lies in the result interval.
"""
from __future__ import annotations

import math


def _dn(x: float) -> float:
    return math.nextafter(x, -math.inf)


def _up(x: float) -> float:
    return math.nextafter(x, math.inf)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: float, hi: float | None = None) -> None:
        if hi is None:
            hi = lo
        if not (math.isfinite(lo) and math.isfinite(hi)):
            raise ValueError("nonfinite interval")
        if lo > hi:
            raise ValueError(f"empty interval [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def exact(num: int, den: int = 1) -> "I":
        """Enclosure of the rational num/den."""
        v = num / den
        return I(_dn(v), _up(v))

    def __add__(self, o: "I | float") -> "I":
        o = _as(o)
        return I(_dn(self.lo + o.lo), _up(self.hi + o.hi))

    __radd__ = __add__

    def __sub__(self, o: "I | float") -> "I":
        o = _as(o)
        return I(_dn(self.lo - o.hi), _up(self.hi - o.lo))

    def __rsub__(self, o: "I | float") -> "I":
        return _as(o) - self

    def __neg__(self) -> "I":
        return I(-self.hi, -self.lo)

    def __mul__(self, o: "I | float") -> "I":
        o = _as(o)
        c = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return I(_dn(min(c)), _up(max(c)))

    __rmul__ = __mul__

    def __truediv__(self, o: "I | float") -> "I":
        o = _as(o)
        if o.lo <= 0.0 <= o.hi:
            raise ZeroDivisionError("interval division by an interval containing 0")
        c = [self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi]
        return I(_dn(min(c)), _up(max(c)))

    def __rtruediv__(self, o: "I | float") -> "I":
        return _as(o) / self

    def sq(self) -> "I":
        if self.lo >= 0.0:
            return I(_dn(self.lo * self.lo), _up(self.hi * self.hi))
        if self.hi <= 0.0:
            return I(_dn(self.hi * self.hi), _up(self.lo * self.lo))
        m = max(-self.lo, self.hi)
        return I(0.0, _up(m * m))

    def sqrt(self) -> "I":
        if self.hi < 0.0:
            raise ValueError("sqrt of a negative interval")
        lo = max(self.lo, 0.0)
        return I(max(0.0, _dn(math.sqrt(lo))), _up(math.sqrt(self.hi)))

    def __repr__(self) -> str:
        return f"[{self.lo:.17g}, {self.hi:.17g}]"


def _as(o: "I | float") -> I:
    if isinstance(o, I):
        return o
    return I(float(o), float(o)) if float(o) == o else I(_dn(float(o)), _up(float(o)))


def hull(a: I, b: I) -> I:
    return I(min(a.lo, b.lo), max(a.hi, b.hi))
