"""Two exact active controls at the minimum residual patch count."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import combinations, product
from sys import stdout

from adaptive_check import replay, require
from four_check import (
    AXIS,
    COLOURS,
    T2,
    Instance,
    Point,
    Ray,
    dot,
    mul,
    orbit,
    spin,
    step,
)


def _dist(x: Point, y: Point) -> Q:
    a, b, c, d = (m - n for m, n in zip(x, y, strict=True))
    return a * a + b * b + dot((c, d), (c, d))


def fixture(*, three: bool) -> Instance:
    """Check the entire diameter, supporting ball, ownership and exterior lists."""
    t = Q(2811, 5000)
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    ref: tuple[Ray, ...] = ((c, -s), (c, s), (Q(-1), Q(0)))
    refs = tuple((*v, Q(0), Q(0)) for v in ref)
    top = 2 * (1 + c)
    r = 1 / top
    require(Q(329, 1000) <= r <= Q(226000, 679999) and c > 0 and s > 0, "support and r")
    u0, _, u2 = orbit(AXIS)
    minus = Q(-1)
    neg = mul(minus, u0)
    if three:
        a = (u0, spin(step(u0), Q(1, 40)))
        b = (mul(minus, u2), spin(neg, Q(1, 40)))
        groups = (a, b, tuple(mul(minus, x) for x in a + b))
        cap = Q(3, 4)
        for p, q in product(a, b):
            w = dot(p, q)
            require(
                (w > 0 and w**2 < cap) or (w < 0 and w**2 > cap),
                "coarse angle shortcut",
            )
    else:
        a = (u0, mul(minus, u2), neg, u2)
        groups = (a, tuple(mul(minus, x) for x in a), ())
    depth = Q(1741, 2000)
    pts = tuple(
        (*mul(Q(1, 25), w), *mul(depth, v))
        for w, rays in zip(ref, groups, strict=True)
        for v in rays
    )
    all_pts = refs + pts
    require(len(set(all_pts)) == len(all_pts), "distinct points")
    require(max(_dist(p, q) for p, q in combinations(all_pts, 2)) == top, "diameter")
    require(all(_dist(p, (Q(0),) * 4) < 1 for p in pts), "strict ball")
    require(
        all(16 * dot(v, v) * depth**2 > top for group in groups for v in group),
        "strict patch",
    )
    ds = tuple(tuple(_dist(p, q) for q in refs) for p in pts)
    require(all(d.count(min(d)) == 1 for d in ds), "strict owners")
    owners = tuple(d.index(min(d)) for d in ds)
    require(
        owners == tuple(i for i, rows in enumerate(groups) for _ in rows),
        "assigned owners",
    )
    far = frozenset(
        (i, j)
        for i, j in combinations(range(8), 2)
        if _dist(pts[i], pts[j]) >= T2 * top
    )
    require(far == {(i, i + 4) for i in range(4)}, "active antipodes only")
    lists = tuple(
        COLOURS - {i for i, d in enumerate(row) if d >= T2 * top} for row in ds
    )
    require(all(row == COLOURS for row in lists), "actual exterior lists")
    return Instance(pts, owners, far, lists, r)


def main() -> None:
    """Check both signed orders against direct fans on both placements."""
    for three in (False, True):
        g = fixture(three=three)
        result = tuple(replay(g, i) for i in range(3))
        counts = tuple((v.passes, v.signed_orders) for v in result)
        require(
            all(v.passes and v.repair is not None for v in result), "adaptive repair",
        )
        stdout.write(
            f"r={g.r}; owners={g.owners}; passes={counts}; repair={result[0].repair}\n",
        )


if __name__ == "__main__":
    main()
