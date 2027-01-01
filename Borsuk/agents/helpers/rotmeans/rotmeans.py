"""Exact Haar blocks on the 25-axis S³ frame. Standard library only.

Ambient coordinates are H = {x in Q(√2,√3,√5)^5 : Σ x_i = 0}.
For Q uniform on SO(H) use F_u=f(Qu), L_u=Q⁻¹∇_S f(Qu).
kernel(k,u,v) returns (FF, FL, LF, LL) *per unit* degree-k energy
∫ f_k² dσ (σ a probability). LL rows belong to u, columns to v.
First means are (ZERO, ZERO_VEC) at every axis.
quadratic_mean sums finite known energies; see NOTES.md for tail bounds.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod

RATIONAL = int | Fraction
RADICANDS = (1, 2, 3, 6, 5, 10, 15, 30)
Terms = tuple[tuple[int, Fraction], ...]


@dataclass(frozen=True)
class Rad:
    """Σ coefficient*√RADICANDS[mask]; canonical sparse coefficients."""
    terms: Terms = ()

    @classmethod
    def rational(cls, q: RATIONAL) -> Rad:
        return cls(((0, Fraction(q)),)) if q else cls()

    def __add__(self, other: Rad) -> Rad:
        d = dict(self.terms)
        for mask, a in other.terms:
            d[mask] = d.get(mask, Fraction(0)) + a
        return Rad(tuple((m, a) for m, a in sorted(d.items()) if a))

    def __neg__(self) -> Rad:
        return Rad(tuple((m, -a) for m, a in self.terms))

    def __sub__(self, other: Rad) -> Rad:
        return self + -other

    def __mul__(self, other: Rad | RATIONAL) -> Rad:
        if not isinstance(other, Rad):
            return Rad(tuple((m, a * other) for m, a in self.terms)) if other else ZERO
        d: dict[int, Fraction] = {}
        for m, a in self.terms:
            for n, b in other.terms:
                x = m ^ n
                d[x] = d.get(x, Fraction(0)) + a * b * RADICANDS[m & n]
        return Rad(tuple((m, a) for m, a in sorted(d.items()) if a))

    def __truediv__(self, other: RATIONAL) -> Rad:
        return self * (1 / Fraction(other))

    def __str__(self) -> str:
        return " + ".join(str(a) + (f"√{RADICANDS[m]}" if m else "")
                          for m, a in self.terms).replace("+ -", "- ") or "0"


Vec = tuple[Rad, ...]
Mat = tuple[Vec, ...]
Jet = tuple[Rad, Rad, Rad]
ZERO = Rad()
ONE = Rad.rational(1)
I = range(5)
ZERO_VEC = (ZERO,) * 5
H: Mat = tuple(tuple(Rad.rational(Fraction(5 * (i == j) - 1, 5))
                     for j in I) for i in I)


def dot(a: Vec, b: Vec) -> Rad:
    return sum((x * y for x, y in zip(a, b, strict=True)), ZERO)


def scale(a: Vec, c: Rad | RATIONAL) -> Vec:
    return tuple(x * c for x in a)


def tangent(u: Vec, v: Vec, t: Rad) -> Vec:
    """P_u v for u,v in H and t=u·v."""
    return tuple(b - a * t for a, b in zip(u, v, strict=True))


def fixed_frame() -> tuple[tuple[str, Vec], ...]:
    """Original simplex, i<j differences, i<j sums; use one sign per pair."""
    pairs = tuple(combinations(I, 2))
    p = Rad(((4, Fraction(1, 10)),))
    d = Rad(((1, Fraction(1, 2)),))
    s = Rad(((7, Fraction(1, 30)),))
    return (
        *((f"p{i+1}", tuple(p * (5 * (a == i) - 1) for a in I)) for i in I),
        *((f"d{i+1}{j+1}", tuple(d * ((a == i) - (a == j)) for a in I)) for i, j in pairs),
        *((f"s{i+1}{j+1}", tuple(s * (5 * ((a == i) + (a == j)) - 2) for a in I))
          for i, j in pairs),
    )


@lru_cache(maxsize=256)
def zonal_jet(k: int, t: Rad) -> Jet:
    """(K,K′,K″) via differentiated Chebyshev recurrence; endpoint safe."""
    if k < 0:
        raise ValueError("negative degree")
    prev: Jet = (ZERO, ZERO, ZERO)
    curr: Jet = (ONE, ZERO, ZERO)
    for _ in range(k):
        a, b, c = curr
        curr, prev = ((t * a * 2 - prev[0], (a + t * b) * 2 - prev[1],
                       (b * 2 + t * c) * 2 - prev[2]), curr)
    return curr[0] / (k + 1), curr[1] / (k + 1), curr[2] / (k + 1)


@dataclass(frozen=True)
class Block:
    ff: Rad
    fl: Vec
    lf: Vec
    ll: Mat

    def contract(self, a: Vec, b: Vec) -> tuple[Rad, Rad, Rad, Rad]:
        """Contract LF with a at u, FL with b at v, LL with a⊗b."""
        return self.ff, dot(b, self.fl), dot(a, self.lf), dot(a, tuple(dot(row, b) for row in self.ll))

    def trace(self) -> Rad:
        """Common-ambient contraction E[L_u·L_v], per unit energy."""
        return sum((self.ll[i][i] for i in I), ZERO)


def kernel(k: int, u: Vec, v: Vec) -> Block:
    """Degree k block for unit inputs in H; k is positive and odd."""
    if k < 1 or k % 2 == 0:
        raise ValueError("expected a positive odd degree")
    t = dot(u, v)
    a, b = tangent(u, v, t), tangent(v, u, t)
    f, g, h = zonal_jet(k, t)
    ll = tuple(tuple(
        h * a[i] * b[j] + g * (H[i][j] - u[i] * u[j] - v[i] * v[j] + t * u[i] * v[j])
        for j in I) for i in I)
    return Block(f, scale(b, g), scale(a, g), ll)


def frame_kernels(k: int) -> tuple[tuple[Block, ...], ...]:
    """All 625 ordered blocks, indexed in fixed_frame() order."""
    frame = fixed_frame()
    return tuple(tuple(kernel(k, u, v) for _, v in frame) for _, u in frame)


def quadratic_mean(energies: Mapping[int, Rad | RATIONAL], u: Vec, v: Vec) -> Block:
    """Sum a finite nonnegative degree-energy spectrum (or truncation)."""
    blocks = [(a, kernel(k, u, v)) for k, a in energies.items()]
    return Block(
        sum((b.ff * a for a, b in blocks), ZERO),
        tuple(sum((b.fl[i] * a for a, b in blocks), ZERO) for i in I),
        tuple(sum((b.lf[i] * a for a, b in blocks), ZERO) for i in I),
        tuple(tuple(sum((b.ll[i][j] * a for a, b in blocks), ZERO) for j in I) for i in I),
    )


def polynomial_integral(k: int) -> tuple[Fraction, ...]:
    """Independent Haar oracle: coefficients of E[U_k(w·u)U_k(w·v)].
    Counts sphere-moment pairings by the number of cross pairs.
    """
    poly = [0] * (k + 1)
    for j in range(k // 2 + 1):
        p = k - 2 * j
        poly[p] = (-1)**j * comb(k-j, j) * 2**p
    out = [Fraction(0)] * (k + 1)
    for p in range(k % 2, k + 1, 2):
        for q in range(k % 2, k + 1, 2):
            denom = prod(range(4, p+q+3, 2))
            for c in range(p % 2, min(p, q) + 1, 2):
                count = comb(p, c) * comb(q, c) * factorial(c)
                count *= prod(range(1, p-c, 2)) * prod(range(1, q-c, 2))
                out[c] += Fraction(count * poly[p] * poly[q], denom)
    return tuple(out)


def evaluate(poly: tuple[Fraction, ...], t: Rad) -> Rad:
    x = ZERO
    for a in reversed(poly):
        x = x * t + Rad.rational(a)
    return x


def verify() -> None:
    from collections import Counter

    frame = fixed_frame()
    assert len(frame) == 25
    u0 = frame[0][1]
    mixture = quadratic_mean({1: Fraction(1, 4), 3: Fraction(3, 4)}, u0, u0)
    assert mixture.ff == ONE and mixture.trace() == Rad.rational(12)
    assert all(dot(u, u) == ONE and sum(u, ZERO) == ZERO for _, u in frame)
    dots = Counter(dot(u, v) for _, u in frame for _, v in frame)
    expected = {
        ONE: 25, ZERO: 170, Rad.rational(Fraction(-1, 4)): 20,
        Rad.rational(Fraction(1, 6)): 60, Rad.rational(Fraction(-2, 3)): 30,
        Rad.rational(Fraction(1, 2)): 40, Rad.rational(Fraction(-1, 2)): 20,
        Rad(((3, Fraction(1, 4)),)): 40, Rad(((3, Fraction(-1, 6)),)): 60,
        Rad(((5, Fraction(1, 4)),)): 20, Rad(((5, Fraction(-1, 4)),)): 20,
        Rad(((6, Fraction(1, 6)),)): 60, Rad(((6, Fraction(-1, 6)),)): 60,
    }
    assert dots == expected
    for k in (1, 3, 5, 7):
        grid = frame_kernels(k)
        oracle = polynomial_integral(k)
        derivative = tuple(i * oracle[i] for i in range(1, len(oracle)))
        second = tuple(i * derivative[i] for i in range(1, len(derivative)))
        jets = {t: (evaluate(oracle, t), evaluate(derivative, t), evaluate(second, t)) for t in dots}
        for t, j in jets.items():
            assert zonal_jet(k, t) == j
        for i, (_, u) in enumerate(frame):
            for j, (_, v) in enumerate(frame):
                b = grid[i][j]
                c = grid[j][i]
                t = dot(u, v)
                f, g, h = jets[t]
                w, z = tangent(u, v, t), tangent(v, u, t)
                s2 = ONE - t*t
                meridian = s2*h - t*g
                assert (b.ff, b.fl, b.lf) == (f, scale(z, g), scale(w, g))
                assert (b.fl, b.lf, b.ll) == (c.lf, c.fl, tuple(zip(*c.ll, strict=True)))
                assert tuple(dot(row, v) for row in b.ll) == ZERO_VEC
                assert tuple(dot(row, z) for row in b.ll) == scale(w, meridian)
                assert b.trace() == g * (Rad.rational(2) + t*t) - h*t*s2
                if i == j:
                    slope = Rad.rational(Fraction(k*(k+2), 3))
                    assert b.ff == ONE and b.fl == b.lf == ZERO_VEC
                    assert b.ll == tuple(tuple((H[a][c] - u[a]*u[c])*slope for c in I) for a in I)
                    assert b.trace() == Rad.rational(k*(k+2))
                elif i < j:
                    # Probes projected onto the common perpendicular of u,v, times s².
                    for e in I:
                        probe = tuple(H[a][e]*s2 - u[a]*u[e] - v[a]*v[e]
                                      + (u[a]*v[e] + v[a]*u[e])*t for a in I)
                        assert tuple(dot(row, probe) for row in b.ll) == scale(probe, g)
                signed = kernel(k, scale(u, -1), v)
                assert (signed.ff, signed.fl, signed.lf, signed.ll) == (-b.ff, scale(b.fl, -1), b.lf, b.ll)
        print(f"k={k}: 625 exact blocks, diagonal trace {k*(k+2)}")
    print("ordered dot counts:", ", ".join(f"{t}: {n}" for t, n in sorted(dots.items(), key=lambda p: str(p[0]))))


if __name__ == "__main__":
    verify()
