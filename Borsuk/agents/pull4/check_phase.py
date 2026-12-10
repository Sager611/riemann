"""Exact checks for the three-phase obstruction in MINIMAL_FAILURES.md."""

# ruff: noqa: D105, INP001, T201

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, isqrt

GRID = 10**24


@dataclass(frozen=True)
class Bound:
    """Closed rational interval."""

    lo: Q
    hi: Q

    def __add__(self, rhs: Bound) -> Bound:
        return Bound(self.lo + rhs.lo, self.hi + rhs.hi)

    def __neg__(self) -> Bound:
        return Bound(-self.hi, -self.lo)

    def __sub__(self, rhs: Bound) -> Bound:
        return self + -rhs

    def __mul__(self, rhs: Bound) -> Bound:
        ends = (self.lo * rhs.lo, self.lo * rhs.hi, self.hi * rhs.lo, self.hi * rhs.hi)
        return Bound(min(ends), max(ends))

    def reciprocal(self) -> Bound:
        """Invert a positive interval."""
        require(self.lo > 0, "nonpositive reciprocal")
        return Bound(1 / self.hi, 1 / self.lo)

    def root(self) -> Bound:
        """Enclose the square root on the grid, outward."""
        require(self.lo >= 0, "negative square root input")
        lo = isqrt((self.lo.numerator * GRID**2) // self.lo.denominator)
        hi = isqrt((self.hi.numerator * GRID**2) // self.hi.denominator) + 1
        return Bound(Q(lo, GRID), Q(hi, GRID))


def require(valid: bool, why: str) -> None:  # noqa: FBT001
    """Fail even with assertions disabled."""
    if not valid:
        raise ValueError(why)


def exact(x: int | Q) -> Bound:
    """Embed a rational as a singleton interval."""
    return Bound(Q(x), Q(x))


def trig(phi: Q, parity: int) -> Bound:
    """Alternating Taylor enclosure for cos (0) or sin (1)."""
    require(0 <= phi < 1 and parity in {0, 1}, "Taylor range")
    hi = sum(((-1)**k * phi**(2 * k + parity) / factorial(2 * k + parity)
              for k in range(7)), Q(0))
    lo = hi - phi**(14 + parity) / factorial(14 + parity)
    return Bound(lo, hi)


Vec = tuple[Bound, Bound, Bound, Bound]
Params = tuple[Q, Q, Q]


def direction(p: Params, *, other: bool = False) -> Vec:
    """Return the paper's u_I or v_L."""
    s, d, f = p
    a = 3 - 5*s
    scale = exact(a*a + 5*s*s + 15*(d*d + f*f)).root().reciprocal()
    c, z = exact(a)*scale, exact(5).root()*exact(s)*scale
    e, g = exact(15).root()*exact(d)*scale, exact(15).root()*exact(f)*scale
    if other:
        return ((exact(-2)*c + exact(5).root()*z)*exact(Q(1, 3)),
                (exact(5).root()*c + exact(2)*z)*exact(Q(1, 3)), -g, -e)
    return c, z, e, g


def rotate(u: Vec, phi: Q) -> Vec:
    """Rotate in the bisector plane by a nonnegative angle."""
    c, s = trig(phi, 0), trig(phi, 1)
    return c*u[0] - s*u[1], s*u[0] + c*u[1], u[2], u[3]


def dot(u: Vec, v: Vec) -> Bound:
    """Enclose the dot product."""
    return u[0]*v[0] + u[1]*v[1] + u[2]*v[2] + u[3]*v[3]


def possible_cells(u: Vec) -> set[int]:
    """Overapproximate the closed-cell list at phase 1/2."""
    c, s = trig(Q(1, 2), 0), trig(Q(1, 2), 1)
    x, y, z, w = c*u[0]+s*u[1], c*u[1]-s*u[0], u[2], u[3]
    i = exact(Q(3, 8)).root()*x
    j = exact(Q(3, 8)).root()*(exact(-2)*x + exact(5).root()*y)*exact(Q(1, 3))
    dz, dw = exact(Q(5, 8)).root()*z, exact(Q(5, 8)).root()*w
    scores = (exact(2)*(i+j), -i-dz, -i+dz, -j-dw, -j+dw)
    floor = max(v.lo for v in scores)
    return {k for k, v in enumerate(scores) if v.hi >= floor}


def dist2(u: Vec, v: Vec, ru: Bound, rv: Bound) -> Bound:
    """Squared distance for unit directions and positive radii."""
    return ru*ru + rv*rv - exact(2)*ru*rv*dot(u, v)


def admissible(p: Params, m: Q) -> None:
    """Check the cone, projection support, and endpoint feasibility."""
    s, d, f = p
    require(0 <= s <= Q(1, 10) and abs(f) <= s and 3*abs(d) <= 1-s
            and 2 - 5*s - 3*abs(f) > 0, f"cone or support: {p}")
    t6 = 9 - 30*s + 30*s*s + 15*(d*d + f*f)
    require((2-5*s)**2 + 15*f*f >= m*m*t6, f"endpoint: {p}")


def replay(r: Q, beta: Q, p: tuple[Params, Params, Params, Params]) -> None:
    """Check the relaxed witness and extend it to three genuine bad phases."""
    h0 = Q(6981, 50000)
    delta = h0 - beta
    m = 1/(2*r) - 1
    rad = exact(r).root()
    for entry in p:
        admissible(entry, m)
    require(p[0][1] >= abs(p[1][1]), "ordering")
    x1, y3, x2, y2 = (direction(v, other=k in {1, 3}) for k, v in enumerate(p))
    relaxed = (dist2(x1, rotate(y3, h0), rad, rad),
               dist2(x2, rotate(y3, delta), rad, rad),
               dist2(x1, rotate(y2, beta), rad, rad), dist2(x2, y2, rad, rad))
    require(all(v.hi < 1 for v in relaxed[:3]) and relaxed[3].lo > 1,
            "relaxed strict signs")

    # Complete each outside endpoint to a diametral pair; shrink the middle pair.
    s3 = p[1][0]
    right: Params = (Q(0), Q(0), Q(0))
    left: Params = (Q(0), -3*s3/(2-5*s3), Q(0))
    admissible(right, m)
    admissible(left, m)
    y1, x3 = direction(right, other=True), direction(left)
    g1, g3 = -dot(x1, y1), -dot(x3, y3)
    require(g1.lo > m and g3.lo > m, "outside partners must fit in the ball")
    c1, c3 = rad*g1, rad*g3
    ry1 = (exact(1-r) + c1*c1).root() - c1
    rx3 = (exact(1-r) + c3*c3).root() - c3
    rmid = (exact(2)*(exact(1) - dot(x2, y2))).reciprocal().root()
    eps = Q(1, 10**7)
    mid, end = beta+eps, h0+2*eps
    require(beta < mid < end-delta and h0 < end < Q(7, 40), "bad phase spacing")
    points = ((x1, rad), (y1, ry1), (rotate(x2, mid), rmid), (rotate(y2, mid), rmid),
              (rotate(x3, end), rx3), (rotate(y3, end), rad))
    require(all(0 < t.lo <= t.hi < rad.lo for _, t in points[1:5]), "interior radii")
    for i, j in combinations(range(6), 2):
        u, ru = points[i]
        v, rv = points[j]
        ds = dist2(u, v, ru, rv)
        if (i, j) in {(0, 1), (2, 3), (4, 5)}:
            require(ds.lo <= 1 <= ds.hi, "constructed unit length")
            require(not possible_cells(u) & possible_cells(v), "phase 1/2 split")
        else:
            require(ds.hi < 1, f"nonunit pair {i},{j} exceeded diameter one")
        require(ds.lo > 0, "distinct points")
    u, v = points[0][0], points[5][0]
    cos_uv = dot(u, v)
    require(-1 < cos_uv.lo <= cos_uv.hi < 1, "noncollinear outer contacts")
    det = v[2]*(u[0]*y1[1] - u[1]*y1[0]) + u[2]*(y1[0]*v[1] - y1[1]*v[0])
    require(det.lo > 0 and Q(1, 100) < r < Q(81, 100), "rank-four extension")
    inv_norm = (exact(2) + exact(2)*cos_uv).root().reciprocal()
    for i, (w, t) in enumerate(points):
        cos_w = -(dot(w, u) + dot(w, v))*inv_norm
        ds = t*t + exact(r) - exact(2)*rad*t*cos_w
        require(0 < ds.lo <= ds.hi < 1, f"opposite contact distance {i}")
    print(f"r={r}, beta={beta}: seven-point Open3 fixture OK; phase 1/2 splits")


if __name__ == "__main__":
    Z = Q(0)
    for r0, beta0, d1, s3, d2, s4 in (
        (309269, 112, 3180103, 876213, 393587, 652609),
        (309240, 114, 3174680, 873471, 324616, 662951),
    ):
        a, b, c, d = (Q(v, 10**7) for v in (d1, s3, d2, s4))
        ends = ((Z, a, Z), (b, Z, -b), (Z, c, Z), (d, Z, -d))
        replay(Q(r0, 10**6), Q(beta0, 1000), ends)
