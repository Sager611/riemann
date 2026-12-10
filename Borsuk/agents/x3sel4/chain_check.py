"""Exact dyadic box verifier for the three-edge chain (REVIEW_REQUEST.md)."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from dataclasses import dataclass
from functools import lru_cache
from itertools import pairwise
from math import isqrt
from sys import stdout
from typing import Self

S = 1 << 44


@dataclass(frozen=True, slots=True)
class I:  # noqa: E742
    """Closed interval in units of 1/S; operations round outwards."""

    lo: int
    hi: int

    def __post_init__(self) -> None:
        """Fail closed on reversed endpoints."""
        if self.lo > self.hi:
            msg = "reversed interval"
            raise ValueError(msg)

    @classmethod
    def rat(cls, n: int, d: int = 1) -> Self:
        """Enclose n/d."""
        return cls(n*S//d, -((-n*S)//d))

    def __add__(self, b: Self) -> Self:
        """Add intervals."""
        return type(self)(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b: Self) -> Self:
        """Subtract intervals."""
        return type(self)(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b: Self) -> Self:
        """Multiply with outward rounding."""
        k = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return type(self)(min(k)//S, -((-max(k))//S))

    def __truediv__(self, b: Self) -> Self:
        """Divide by a positive interval."""
        if b.lo <= 0:
            msg = "nonpositive interval divisor"
            raise ValueError(msg)
        parts = tuple((x*S, y) for x in (self.lo, self.hi) for y in (b.lo, b.hi))
        return type(self)(min(x//y for x,y in parts), max(-((-x)//y) for x,y in parts))

    def sq(self) -> Self:
        """Square the interval."""
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        high = max(self.lo**2, self.hi**2)
        return type(self)(low//S, -((-high)//S))

    def sqrt(self) -> Self:
        """Enclose the square root on the nonnegative part."""
        if self.hi < 0:
            msg = "empty nonnegative interval"
            raise ValueError(msg)
        # sqrt is used only on scalars known nonnegative by hypothesis.
        high = self.hi*S
        upper = isqrt(high)
        return type(self)(isqrt(max(0, self.lo)*S), upper + int(upper*upper != high))

    def clip(self, low: Self, high: Self) -> Self:
        """Intersect with the outer endpoints of low and high."""
        return type(self)(max(self.lo, low.lo), min(self.hi, high.hi))


Q = I.rat
Z, O, TWO = Q(0), Q(1), Q(2)  # noqa: E741
HALF, L = Q(1, 2), Q(1, 4)
SQRT3HALF = Q(3, 4).sqrt()
R0, R1, R2 = Q(1521, 5000), Q(329, 1000), Q(1, 3)
T2 = Q(998001, 1000000)
AMIN = Q(31, 100)
PMAX = Q(23, 25)


def _sin(c: I) -> I:
    return (O-c.sq()).sqrt()


@lru_cache(maxsize=4096)
def _angles(endpoint: int) -> tuple[I, I, I, I, I]:
    # cg,sg = cos/sin(g_min); ce,se = cos/sin(g_min - 2 psi*).
    r = I(endpoint, endpoint)
    cr = O/(TWO*r)-O
    cg, sg = TWO*cr.sq()-O, TWO*cr*_sin(cr)
    p = (O-TWO*r)/(TWO*r.sqrt()*(r-L.sq()).sqrt())
    cp, sp = O-TWO*p.sq(), TWO*p*_sin(p)
    return cg, sg, cg*cp+sg*sp, sg*cp-cg*sp, cp


def _outer(  # noqa: PLR0913
    b: I, d: I, r: I, c: I, cm: I, threshold: I,
) -> tuple[I, I, I, I] | None:
    s = r-d
    aa = s-b.sq()
    if aa.hi < AMIN.sq().lo:
        return None
    a = aa.clip(AMIN.sq(), r-L.sq()).sqrt()
    q = (threshold-s-r+TWO*b*L*cm)/(TWO*a*c)
    p = (O-r-s)/(TWO*r.sqrt()*a)
    if q.lo > S or p.lo > PMAX.hi:
        return None
    return s, a, q.clip(Z, O), p.clip(Z, PMAX)


def _cap_upper(r: I, d: I, h: I, b: I, f: I, cos_long: I, upper: int) -> int:  # noqa: PLR0913
    # If the corners below are all defined, they enclose max(0, q_long).
    s, t = I(r.lo-d.hi, r.lo-d.hi), I(r.lo-h.hi, r.lo-h.hi)
    if s.lo <= b.sq().hi or t.lo <= f.sq().hi:
        return upper
    m = O-s-t
    best = 0
    for i in (I(b.lo, b.lo), I(b.hi, b.hi)):
        a = (s-i.sq()).sqrt()
        for j in (I(f.lo, f.lo), I(f.hi, f.hi)):
            v = (m+TWO*i*j*cos_long)/(TWO*a*(t-j.sq()).sqrt())
            best = max(best, v.hi)
    return min(upper, best)


def _discard(box: tuple[I, ...], threshold: I, *, require_near: bool = True) -> bool:
    r, cb, b, d, f, h = box
    if d.lo > h.hi:  # outer vertices can be interchanged
        return True
    c = (r-L.sq()).sqrt()
    angles = _angles(r.lo)
    if require_near:
        qn = (threshold-TWO*r+TWO*L.sq()*cb)/(TWO*c.sq())
        if qn.lo > angles[2].hi:
            return True
    plus = SQRT3HALF*_sin(cb)
    cm = (plus-HALF*cb).clip(Z, HALF)
    cl = Z-plus-HALF*cb
    first = _outer(b, d, r, c, cm, threshold)
    second = _outer(f, h, r, c, cm, threshold)
    if first is None or second is None:
        return True
    s, a, _, _ = first
    t, z, _, _ = second
    cap = (O-s-t+TWO*b*f*cl)/(TWO*a*z)
    upper = _cap_upper(r, d, h, b, f, cl, cap.hi)
    return _separate(angles, first, second, upper)


def _separate(
    angles: tuple[I, I, I, I, I], first: tuple[I, I, I, I],
    second: tuple[I, I, I, I], upper: int,
) -> bool:
    cg, sg, ce, se, _ = angles
    _, _, q, p = first
    _, _, v, j = second
    p, j = I(p.hi, p.hi), I(j.hi, j.hi)
    cn = _sin(p)*_sin(j)-p*j  # cos(upper bound on psi1+psi2)
    if cn.lo <= cg.hi:
        sn = p*_sin(j)+j*_sin(p)
        if (cn*cg+sn*sg).lo <= upper:
            return False
    q, v = I(q.lo, q.lo), I(v.lo, v.lo)
    sd, sv = _sin(q), _sin(v)
    cd = q*v-sd*sv  # cos(upper bound on delta1+delta2)
    return cd.lo > ce.hi or (cd*ce+(q*sv+v*sd)*se).lo > upper


def _slices(left: I, right: I) -> tuple[I, ...]:
    parts = 256
    cuts = tuple(left.lo + (right.hi - left.lo)*i//parts for i in range(parts + 1))
    return tuple(I(lo, hi) for lo, hi in pairwise(cuts))


def _small_angles(left: I, right: I, ceiling: I) -> None:
    for r in _slices(left, right):
        ce = I(_angles(r.hi)[2].lo, _angles(r.lo)[2].hi)
        upper = (TWO*(r-L.sq())*ce-T2+TWO*r)/(TWO*L.sq())
        if upper.hi >= ceiling.lo:
            msg = "small-angle envelope did not separate"
            raise ValueError(msg)


def _star() -> None:
    for r in _slices(R0, R2):
        cr = O/(TWO*r)-O
        wrap = (O+TWO*cr)*(HALF*(O-cr)).sqrt()
        w = (r-L.sq()).sqrt()/(r.sqrt()*wrap)
        if w.hi >= S or (TWO*r+(O-TWO*r)*w+TWO*Q(1, 11)*L*r.sqrt()).hi >= T2.lo:
            msg = "wrapped-cap star bound did not separate"
            raise ValueError(msg)


def _sweep(threshold: I, limit: int, angle_cap: I, *, require_near: bool) -> int:
    cg, _, _, _, cp = _angles(R0.lo)
    if not (R0.hi < R1.lo and cp.lo > cg.hi):
        msg = "g_min > 2 psi at lower radius not verified"
        raise ValueError(msg)
    b = I(L.lo, Q(483, 1000).hi)
    d = I(0, Q(171, 1000).hi)
    start = (I(R0.lo, R1.hi), I(HALF.lo, angle_cap.hi), b, d, b, d)
    stack = [start]
    boxes = 0
    # Angle sensitivity is greatest in radius; depth and radial slack dominate phase.
    weights = (23, 1, 4, 7, 4, 7)
    while stack:
        box = stack.pop()
        boxes += 1
        if boxes > limit:
            msg = f"box budget exhausted at {tuple((a.lo/S, a.hi/S) for a in box)}"
            raise ValueError(msg)
        if _discard(box, threshold, require_near=require_near):
            continue
        k = max(range(6), key=lambda i: weights[i]*(box[i].hi-box[i].lo))
        lo, hi = box[k].lo, box[k].hi
        mid = (lo+hi)//2
        if mid in (lo, hi):
            msg = f"undecided singleton: {tuple((a.lo/S, a.hi/S) for a in box)}"
            raise ValueError(msg)
        stack.extend((
            (*box[:k], I(mid, hi), *box[k+1:]),
            (*box[:k], I(lo, mid), *box[k+1:]),
        ))
    return boxes


def _run(threshold: I, limit: int) -> None:
    _small_angles(R0, R1, Q(4, 5))
    _small_angles(R1, R2, Q(1, 4))
    _star()
    boxes = _sweep(threshold, limit, SQRT3HALF, require_near=True)
    stdout.write(f"Chain: all {boxes} exact dyadic boxes excluded.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="weaken threshold on the control box",
    )
    parser.add_argument("--limit", type=int, default=400_000)
    args = parser.parse_args()
    control = (Q(30626, 100000), Q(763, 1000), L, Z, L, Z)
    if not _discard(control, Q(995, 1000) if args.mutate else T2):
        msg = "near-optimal control box was not excluded"
        raise ValueError(msg)
    _run(T2, args.limit)
