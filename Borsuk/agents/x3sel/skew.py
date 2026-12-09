"""Triangle-free skew tube: a lower-row exact reserve test."""

# ruff: noqa: INP001
from collections.abc import Sequence
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
from sys import stdout

from adaptive import first_extension, pure_axis
from fans import Edge, Point, require
from loans import common_axis, loan_signs, neighbours
from packed import colours
from third import Instance

type Plane = tuple[Q, Q]
type Position = tuple[Q, Q, Q, Q]
ZERO = Q(0)
TURN_C, TURN_S = Q(119, 169), Q(120, 169)
MIX = (Q(0), Q(1, 5), Q(2, 5), Q(12, 29), Q(1, 2), Q(2, 3), Q(1))
CUT = Q(226_000, 679_999)
LOW = Q(1521, 5000)


def rotate(p: Plane) -> Plane:
    """Turn 120 degrees counterclockwise in the coefficient basis."""
    a, b = p
    return -b, a - b


def orbit(p: Plane) -> tuple[Plane, Plane, Plane]:
    """Keep the three directed rays, not only the axis."""
    return p, rotate(p), rotate(rotate(p))


def _blend(x: Plane, y: Plane, t: Q) -> Position:
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    a, b = x
    d, e = y
    return (
        TURN_C * c * a + TURN_S * s * d,
        TURN_C * c * b + TURN_S * s * e,
        TURN_S * c * a - TURN_C * s * d,
        TURN_S * c * b - TURN_C * s * e,
    )


def _owner(x: Position) -> int | None:
    a, b, _, _ = x
    scores = (2 * a - b, 2 * b - a, -a - b)
    top = max(scores)
    return scores.index(top) if scores.count(top) == 1 else None


def _sq(p: tuple[int, int]) -> int:
    a, b = p
    return a * a - a * b + b * b


def _d2(x: Point, y: Point) -> int:
    a, b, c, d = (u - v for u, v in zip(x, y, strict=True))
    return _sq((a, b)) + _sq((c, d))


def _integers(points: Sequence[Position]) -> tuple[int, tuple[Point, ...]]:
    scale = lcm(*(u.denominator for x in points for u in x))
    return scale, tuple(
        (int(a * scale), int(b * scale), int(c * scale), int(d * scale))
        for a, b, c, d in points
    )


def certify(points: tuple[Position, ...], *, gram_den: int) -> tuple[Instance, Q]:
    """Normalize by the exact full diameter, then check ball, owners and lists."""
    scale, rows = _integers(points)
    own = tuple(_owner(x) for x in points)
    require(all(k is not None for k in own), "all owners strict")
    owners = tuple(k for k in own if k is not None)
    require(len(set(rows)) == len(rows), "distinct points")
    origin = (0, 0, 0, 0)
    top = max(_d2(a, b) for a, b in combinations(rows, 2))
    require(0 < top <= gram_den * scale * scale, "diameter")
    rad = _d2(rows[0], origin)
    radius = Q(rad, top)
    require(LOW <= radius <= CUT, "loan-free radius row")
    require(all(_d2(p, origin) <= rad for p in rows), "ball")
    require(
        all(_d2(p, origin) == rad and p[2:] == (0, 0) for p in rows[:3]),
        "contacts in W",
    )
    require(
        tuple(sum(p[i] for p in rows[:3]) for i in range(4)) == origin,
        "centred contact triangle",
    )
    ext, patch = [], []
    for i, (_, _, c, d) in enumerate(rows):
        (patch if 16 * _sq((c, d)) > top else ext).append(i)
    require(set(range(3)) <= set(ext), "contacts exterior")
    edges: set[Edge] = set()
    for i, j in combinations(range(len(rows)), 2):
        if 10**6 * _d2(rows[i], rows[j]) >= 998001 * top:
            edges.add((i, j))
    require(
        all(
            owners[i] != owners[j] or tuple(sorted((i, j))) not in edges
            for i, j in combinations(ext, 2)
        ),
        "frozen exterior proper",
    )
    ls = tuple(
        frozenset(range(5)) - {owners[j] for j in ext if tuple(sorted((i, j))) in edges}
        for i in patch
    )
    patch_edges = {
        (i, j)
        for i, j in combinations(range(len(patch)), 2)
        if (patch[i], patch[j]) in edges
    }
    own = tuple(owners[i] for i in patch)
    require(all(i in a for i, a in zip(own, ls, strict=True)), "own colour survives")
    pts = tuple(rows[i] for i in patch)
    return Instance(
        pts, patch_edges, own, neighbours(patch_edges, len(pts)), ls,
    ), radius


def build(width: Q) -> tuple[Instance, Q]:
    """Take two identical triads of narrow arcs with maximal matches."""
    c = (1 - 3 * width * width) / (1 + 3 * width * width)
    d = 2 * width / (1 + 3 * width * width)
    q = 1 / (c + d)  # Parent diameter is 1 at bearing gap 120 + 2*delta.
    parent = (*orbit((q * (c + d), 2 * q * d)), *orbit((q * (c - d), -2 * q * d)))
    contacts = tuple((a, b, ZERO, ZERO) for a, b in orbit((q, ZERO)))
    vertices = {_blend(x, y, t) for x, y, t in product(parent, parent, MIX)}
    points = contacts + tuple(
        sorted(x for x in vertices - set(contacts) if _owner(x) is not None),
    )
    out, r = certify(points, gram_den=3)
    require(r == q * q / 3, "parent unit pairs retained")
    return out, r


def _main() -> None:
    for width in (Q(1, 1000), Q(1, 100)):
        ins, r = build(width)
        ans = first_extension(ins)
        if ans is not None:
            require(not any(f.active for f in ans), "no loan in this band")
            plus = loan_signs(ans, ins.owners, ins.adj, ins.lists)
            require(plus == 0, "pure loan mask")
            cs = colours(ans, ins.owners, 0)
            require(all(cs[i] != cs[j] for i, j in ins.edges), "witness proper")
            require(all(c in a for c, a in zip(cs, ins.lists, strict=True)), "lists")
        stdout.write(
            f"width={width}, r={r}, patch={len(ins.points)}, "
            f"far={len(ins.edges)}, independent={ans is not None}, "
            f"shared={common_axis(ins.points, ins.owners, ins.adj)}, "
            f"common pure={pure_axis(ins)}\n",
        )


if __name__ == "__main__":
    _main()
