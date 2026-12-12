"""Exact uniform nonedge, score-list and margin checks for the two-chord family."""

# ruff: noqa: INP001, T201  # Standalone command-line replay.

from __future__ import annotations

from argparse import ArgumentParser
from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from sys import exit as stop

V = tuple[Q, ...]
Frame = Callable[[V], V]
ListPair = tuple[tuple[int, ...], tuple[int, ...]]
R0, R1 = Q(31, 100), Q(311, 1000)
EPS = Q(1, 100)
TAU = (Q(4, 5), Q(5, 6))  # brackets sqrt(2/3)
THETA = Q(3801, 12500)
SCALE = 10**12


def require(condition: bool, message: str) -> None:  # noqa: FBT001
    """Exit on a failed predicate, even under -O."""
    if not condition:
        stop(message)


@dataclass(frozen=True)
class Box:
    """Closed rational enclosure of one real scalar."""

    lo: Q
    hi: Q

    @classmethod
    def point(cls, value: int | Q) -> Box:
        """Enclose an exact scalar."""
        return cls(Q(value), Q(value))

    def __add__(self, other: Box) -> Box:
        """Enclose the sum."""
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self) -> Box:
        """Negate and reverse the endpoints."""
        return Box(-self.hi, -self.lo)

    def __sub__(self, other: Box) -> Box:
        """Enclose the difference."""
        return self + (-other)

    def __mul__(self, other: Box) -> Box:
        """Enclose all endpoint products."""
        pairs = product((self.lo, self.hi), (other.lo, other.hi))
        ends = tuple(a * b for a, b in pairs)
        return Box(min(ends), max(ends))

    def inverse(self) -> Box:
        """Invert a strictly positive enclosure."""
        require(self.lo > 0, "nonpositive denominator")
        return Box(1 / self.hi, 1 / self.lo)

    def root(self) -> Box:
        """Take outward square roots on the rational grid."""
        require(self.lo >= 0, "negative root bound")
        lo, hi = (
            isqrt(v.numerator * SCALE**2 // v.denominator)
            for v in (self.lo, self.hi)
        )
        return Box(Q(lo, SCALE), Q(hi + 1, SCALE))

    def square(self) -> Box:
        """Square, including zero if the interval straddles it."""
        lo = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Box(Q(lo), max(self.lo**2, self.hi**2))


IV = tuple[Box, ...]


def balanced() -> tuple[V, V]:
    """Return B and C in score coordinates."""
    def endpoint(a: int, b: int) -> V:
        return tuple(
            Q(1, 5) - Q(int(i in (a, b)), 2) + EPS * (int(i == 0) - Q(1, 5))
            for i in range(5)
        )
    return endpoint(1, 2), endpoint(3, 4)


def geometry(*, incompatible: bool) -> None:
    """Check the full radius interval and all nonedges."""
    f = Box.point
    zero = f(0)
    half = f(Q(1, 2))
    critical = (f(4) - f(6).root()) * f(Q(1, 5))
    require(
        Q(3101, 10000) < critical.lo <= critical.hi < Q(1551, 5000),
        "threshold bracket",
    )
    h = (Box(R0, R1) - f(Q(1, 4))).root()
    require(Q(6, 25) < h.lo <= h.hi < Q(1, 4) and h.hi - h.lo < Q(1, 400), "h interval")
    require(Q(3, 25)**2 < R0 / 20, "score scale lower bound")
    require(TAU[0]**2 < Q(2, 3) < TAU[1]**2, "tau bracket")
    require(Q(3, 5)**2 < Q(3, 8), "proper-support ratio must be below VF ratio")

    # Coordinates in the orthonormal basis (b,d,t,n), not score coordinates.
    inv_s = critical.root().inverse()
    a = (critical - f(Q(1, 4))).root() * inv_s
    d = half * inv_s
    inv5, inv6 = f(Q(1, 5)).root(), f(Q(1, 6)).root()
    shift = f(2 * EPS) * inv5
    shift_f = shift * f(Q(3, 2)).root()
    w, g = inv5 + shift, inv5 * inv6 + shift_f
    b: IV = ((w + g) * a, (w - g) * d, inv6, zero)
    w, g = shift, f(2) * inv5 * inv6 + shift_f
    c: IV = ((w + g) * a, (w - g) * d, -inv6, zero)
    k = (
        (Q(1), Q(0)) if incompatible else (Q(0), Q(1)),
        (Q(8, 17), Q(-15, 17)),
        (Q(-8, 17), Q(-15, 17)),
    )
    z = tuple((-h, zero, f(t / 2), f(n / 2)) for t, n in k)
    points: tuple[IV, ...] = ((h, half, zero, zero), (h, -half, zero, zero), *z, b, c)
    names = ("x", "y", "z0", "z+", "z-", "B", "C")
    unit = {(0, 1), (5, 6)}
    pairs = set(combinations(range(len(points)), 2)) - unit
    nonedge_count = 19
    require(len(pairs) == nonedge_count, "nonedge coverage")
    for i, j in sorted(pairs):
        bounds = [(u - v).square() for u, v in zip(points[i], points[j], strict=True)]
        name = f"{names[i]}--{names[j]}"
        lower = sum(v.lo for v in bounds)
        require(lower <= 1, f"incompatible {name}: distance squared > 1")
        require(sum(v.hi for v in bounds) <= Q(97, 100), f"uncertified margin: {name}")

    beta = (Q(30, 64), Q(17, 64), Q(17, 64))
    require(all(v > 0 for v in beta) and sum(beta) == 1, "transverse weights")
    require(all(t*t + n*n == 1 for t, n in k), "contact heights")
    for col in zip(*k, strict=True):
        require(sum(w * v for w, v in zip(beta, col, strict=True)) == 0, "balance")
    (t0, n0), (t1, n1), (t2, n2) = k
    require((t1-t0)*(n2-n0) != (t2-t0)*(n1-n0), "transverse affine rank")
    a0, a1 = balanced()
    require(THETA < R0, "interior norm")
    for v in (a0, a1):
        require(sum(v) == 0 and sum(i*i for i in v) == THETA, "interior endpoint")
    chord2 = sum((u-v)**2 for u, v in zip(a0, a1, strict=True))
    require(chord2 == 1, "balanced edge equality")
    require(2 * R1 < 1 and (Q(5, 7))**2 > Q(2, 7), "mass cap")
    require(Q(97, 100) + Q(3, 100)*Q(5, 7) == Q(347, 350), "final margin")


def identity(v: V) -> V:
    """Keep the original scores."""
    return v


def reverse(v: V) -> V:
    """Reverse every score."""
    return tuple(-a for a in v)


def turn_b(v: V) -> V:
    """Quarter-turn the two pair-difference directions."""
    a, b = (v[1]+v[2])/2, (v[3]+v[4])/2
    c, d = (v[1]-v[2])/2, (v[3]-v[4])/2
    return (v[0], a-d, a+d, b+c, b-c)


def turn_v(v: V) -> V:
    """Negate the last-three-coordinate deviations from their mean."""
    mean = sum(v[2:], Q())/3
    return (*v[:2], *(2*mean-a for a in v[2:]))


def maxima(v: V) -> tuple[int, ...]:
    """Return the full closed-cell list."""
    top = max(v)
    return tuple(i for i, a in enumerate(v) if a == top)


def kind(i: int, x: V, y: V) -> str:
    """Classify one common label using the coefficient-difference signs."""
    classes = {1: "VF", 2: "balanced", 3: "VF"}
    diff = tuple(a-b for a, b in zip(x, y, strict=True))
    signs = tuple(diff[i]-a for j, a in enumerate(diff) if j != i)
    n = sum(a > 0 for a in signs)
    require(all(signs) and n in classes, "remainder class in a common closed cell")
    return classes[n]


def scores(*, wrong_repair: bool) -> None:
    """Check all three parameter branches, including the equality ties."""
    native: tuple[ListPair, ...] = (
        ((2, 3, 4), (1,)), ((0, 2, 3, 4), (0, 1)), ((0,), (0,)),
    )
    cases: tuple[tuple[str, Frame, tuple[ListPair, ...], tuple[str, ...]], ...] = (
        ("identity", identity, native, ("balanced",)),
        ("B-turn", turn_b, (((4,), (0,)),)*3, ("balanced",)),
        ("VF-turn", turn_v, native, ()),
        ("reversal", identity if wrong_repair else reverse, (((1,), (2, 3, 4)),)*3, ()),
    )
    domains = (
        ((-EPS, True), (Q(0), False)),
        ((Q(0), True),),
        ((Q(0), False), (EPS, True)),
    )
    x0, y0 = (1, -4, 1, 1, 1), (3, 3, -2, -2, -2)
    b, c = balanced()
    for name, t, lists, bal in cases:
        tb, tc = t(b), t(c)
        shared = set(maxima(tb)) & set(maxima(tc))
        got_bal = tuple(sorted(kind(i, tb, tc) for i in shared))
        require(got_bal == bal, f"{name}: balanced edge capture")
        if name == "reversal":
            for v in (tb, tc):
                gaps = (max(v)-a for a in v if a < max(v))
                require(all(g >= Q(2, 5) for g in gaps), "balanced reversal gap")
        for branch, (domain, expected) in enumerate(zip(domains, lists, strict=True)):
            for (u, included), tau in product(domain, TAU):
                p = tuple(a + tau*b0 for a, b0 in zip(x0, y0, strict=True))
                x = t(tuple(a + u*b0 for a, b0 in zip(x0, p, strict=True)))
                y = t(tuple(tau*a + u*b0 for a, b0 in zip(y0, p, strict=True)))
                for v, wanted in zip((x, y), expected, strict=True):
                    got = maxima(v)
                    ok = got == wanted if included else set(wanted) <= set(got)
                    require(ok, f"{name}: score lists on branch {branch}")
                    if name == "reversal":
                        gaps = ((max(v)-a)*Q(3, 25) for a in v if a < max(v))
                        require(all(g >= Q(2, 5) for g in gaps), "VF reversal gap")
                shared = set(expected[0]) & set(expected[1])
                vf = tuple(sorted(kind(i, x, y) for i in shared))
                want_vf = ("VF",) if branch and name in ("identity", "VF-turn") else ()
                require(vf == want_vf, f"{name}: VF edge capture")
    print("OK: separate pressures, equality ties, joint reversal (all three branches)")


def main() -> None:
    """Replay the certificate or reject a named mutation."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutant", choices=("incompatible", "identity"), default="")
    args = parser.parse_args()
    geometry(incompatible=args.mutant == "incompatible")
    scores(wrong_repair=args.mutant == "identity")
    print("OK: 19 nonedges ≤97/100; 5 contacts; squared-diameter bound 347/350")


if __name__ == "__main__":
    main()
