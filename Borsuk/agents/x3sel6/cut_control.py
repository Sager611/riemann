"""A 96° repeated-match counterexample on the upper loan-free band."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import combinations
from sys import stdout

from adaptive_check import replay, require
from four_check import AXIS, COLOURS, CUT, T2, Instance, Point, dot, mul, spin, step


def _dist(x: Point, y: Point) -> Q:
    a, b, c, d = (m - n for m, n in zip(x, y, strict=True))
    return a * a + b * b + dot((c, d), (c, d))


def fixture() -> Instance:
    """Recompute radius, far graph and the actual frozen lists."""
    t = Q(2811, 5000)
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    zero = Q(0)
    contacts = ((c, -s, zero, zero), (c, s, zero, zero), (Q(-1), zero, zero, zero))
    top = 2 * (1 + c)
    r = 1 / top
    require(Q(329, 1000) <= r <= CUT and c > 0 and s > 0, "radius and contacts")
    b = Q(873, 2000)
    a, x, y = Q(7513, 10000), Q(447, 1250), Q(1651, 2000)
    v = mul(b, AXIS)
    w = spin(v, Q(641, 1000))
    pts = ((zero, -a, *v), (x, -y, *step(v)), (x, y, *w), (zero, a, *step(w)))
    require(
        max(_dist(p, q) for p, q in combinations(contacts + pts, 2)) == top,
        "diameter",
    )
    require(all(_dist(p, (zero,) * 4) <= 1 for p in pts), "ball")
    require(16 * b * b > top, "strict depth")
    # cos(phi) = dot(v,w)/b². sin(6°) > 209/2000 by pi > 333/106.
    lower = Q(333, 3180)
    require(lower - lower**3 / 6 > Q(209, 2000), "6° sine floor")
    require(-Q(209, 2000) < dot(v, w) / (b * b) < 0, "phi in (90°,96°)")
    ds = tuple(tuple(_dist(p, q) for q in contacts) for p in pts)
    require(all(d.count(min(d)) == 1 for d in ds), "owners strict")
    owners = tuple(d.index(min(d)) for d in ds)
    far = frozenset(
        (i, j)
        for i, j in combinations(range(len(pts)), 2)
        if _dist(pts[i], pts[j]) >= T2 * top
    )
    lists = tuple(
        COLOURS - {i for i, d in enumerate(row) if d >= T2 * top} for row in ds
    )
    return Instance(pts, owners, far, lists, r)


def main() -> None:
    """Check a genuine signed repeated match, but no selector failure."""
    g = fixture()
    require(g.owners == (0, 0, 1, 1) and g.far == {(0, 2), (1, 3)}, "far matches")
    require(g.lists == (COLOURS - {1},) * 2 + (COLOURS - {0},) * 2, "lists")
    out = replay(g, 2)
    require(out.repair is not None, "actual-list repair")
    stdout.write(f"r={g.r}; far={sorted(g.far)}; repair={out.repair}\n")


if __name__ == "__main__":
    main()
