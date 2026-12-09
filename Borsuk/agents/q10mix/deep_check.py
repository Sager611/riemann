"""Exact planar 6-colour repair on the 435-point TRI2 counterexample."""

from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path

from barrier_check import require
from far090_fit import less

Scalar = tuple[int, int]  # a + b sqrt(3)
Point = tuple[tuple[Scalar, ...], int]
RAW = Path(__file__).resolve().parents[1] / "open3/cex_points.txt"


def point(record: str) -> Point:
    parsed = tuple(F(x) for x in record.split())
    require(len(parsed) == 8, "expected four Q(sqrt(3)) coordinates")
    m = lcm(*(x.denominator for x in parsed))
    a = tuple(int(x * m) for x in parsed)
    return tuple(zip(a[::2], a[1::2], strict=True)), m


def dist2(p: Point, q: Point) -> tuple[Scalar, int]:
    x, d = p
    y, e = q
    diff = tuple(
        (a * e - c * d, b * e - f * d) for (a, b), (c, f) in zip(x, y, strict=True)
    )
    return (sum(a * a + 3 * b * b for a, b in diff), sum(2 * a * b for a, b in diff)), (
        d * e
    ) ** 2


def main() -> None:
    rows = (line.partition("#")[0].strip() for line in RAW.read_text().splitlines())
    x = tuple(point(row) for row in rows if row)
    require(len(x) == len(set(x)) == 435, "435 distinct exact point records")
    anchors = tuple(
        point(c)
        for c in ("0 0 0 1/3 0 0 0 0", "-1/2 0 0 -1/6 0 0 0 0", "1/2 0 0 -1/6 0 0 0 0")
    )
    require(x[:3] == anchors, "contact order")
    origin = point("0 0 0 0 0 0 0 0")
    for p in x:
        (a, b), d = dist2(p, origin)
        require(not less((d, 0), (3 * a, 3 * b)), "ball")
    edges: set[tuple[int, int]] = set()
    for i, j in combinations(range(len(x)), 2):
        val, den = dist2(x[i], x[j])
        require(not less((den, 0), val), "pair diameter")
        if val == (den, 0):
            edges.add((i, j))
    require(
        len(edges) == 867 and {(0, 1), (0, 2), (1, 2)} <= edges,
        "expected exact unit graph",
    )
    labels = [0, 3, 4]
    moved_p: set[int] = set()
    moved_q: set[int] = set()
    for i, (p, _) in enumerate(x[3:], 3):
        s, t = p[2:]
        q = int(less(s, (0, 0))) + 2 * int(less(t, (0, 0)))
        if s == t == (0, 0):
            q = 1
        if q == 0 and (0, i) in edges:
            moved_p.add(i)
            q = 4
        if q == 3 and (1, i) in edges:
            moved_q.add(i)
            q = 5
        labels.append(q)
    cross = sum(
        (i in moved_p and j in moved_q) or (i in moved_q and j in moved_p)
        for i, j in edges
    )
    require(cross > 0, "original merged moved sets actually fail")
    require(
        all(labels[i] != labels[j] for i, j in edges),
        "six-class repair separates all unit pairs",
    )
    print(
        f"CERTIFIED: 435 planar points; {cross} unit edges between old moved sets; 0 monochromatic unit pairs after separating them."
    )


if __name__ == "__main__":
    main()
