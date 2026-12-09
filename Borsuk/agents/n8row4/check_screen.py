"""Exact geometry replay for Section B at h=7/50 (no fan enumeration)."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from sys import argv

Z = (0,) * 9
AXES = ((1, 1, -1, -1), (1, -1, 1, -1))
M = 10**6


def sign(a: int, b: int = 0) -> int:
    """Sign of a + b√2, without approximation."""
    if not a or not b or (a > 0) == (b > 0):
        return int(a > 0 or b > 0) - int(a < 0 or b < 0)
    d = a * a - 2 * b * b
    return (int(a > 0) - int(a < 0)) * (int(d > 0) - int(d < 0))


def require(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(message)


@dataclass(frozen=True)
class Point:
    """Numerators u + v√2 and common denominator d, in V₄ ⊕ ℝ⁵."""

    u: tuple[int, ...]
    v: tuple[int, ...]
    d: int

    def compare_square(self, y: Point, p: int, q: int = 1) -> int:
        """Compare squared distance to p/q."""
        a = b = 0
        for u, v, uy, vy in zip(self.u, self.v, y.u, y.v, strict=True):
            s, t = u * y.d - uy * self.d, v * y.d - vy * self.d
            a += s * s + 2 * t * t
            b += 2 * s * t
        return sign(q * a - p * (self.d * y.d) ** 2, q * b)


def doublet(i: int, j: int, scale: int) -> tuple[Point, Point]:
    c, s, d = M * M - j * j, 2 * M * j, M * M + j * j
    v = tuple(c * a + s * b for a, b in zip(AXES[i], AXES[1 - i], strict=True))
    u = (d * d, 2 * c * d, 2 * s * d, 2 * (c * c - s * s), 4 * c * s)
    axial = tuple(75 * d * a for a in v)
    transverse = tuple((-1) ** i * scale * a for a in u)
    den = 300 * d * d
    return (
        Point(axial + transverse, Z, den),
        Point(tuple(-a for a in axial) + transverse, Z, den),
    )


def main() -> None:
    require(argv[1:] in ([], ["--mutate"]), "unexpected arguments")
    scale = 15 if argv[1:] else 14  # h = scale/100
    # t_max < ((3 - 2 sqrt(2))/8 - (7/50)^2)/16.
    require(sign(7108 * M - 320000 * 61, -5000 * M) > 0, "t range")
    origin = Point(Z, Z, 1)
    contacts = [
        Point(Z, tuple(4 * int(i == j) - 1 for j in range(4)) + Z[4:], 8)
        for i in range(4)
    ]
    high = [
        Point(Z, (5, 1, -3, -3, 0, 0, 8, 0, 0), 24),
        Point(Z, (5, -3, 1, -3, 0, 0, -8, 0, 0), 24),
    ]
    pairs = [doublet(i, j, scale) for i in range(2) for j in range(1, 62)]
    points = contacts + high + [p for pair in pairs for p in pair]
    require(len(points) == 250, "point count")
    for x in points:
        require(sum(x.u[:4]) == sum(x.v[:4]) == 0, "nonzero axial sum")
        require(x.compare_square(origin, 3, 8) <= 0, "ball violation")
    for i, j in combinations(range(len(points)), 2):
        x, y = points[i], points[j]
        require(x.compare_square(y, 0) > 0, f"duplicate {i},{j}")
        require(x.compare_square(y, 1) <= 0, f"diameter violation {i},{j}")
    for x, y in combinations(contacts, 2):
        require(x.compare_square(y, 1) == 0, "lost tetrahedron edge")
    require(high[0].compare_square(high[1], 1) == 0, "lost high unit pair")
    for x, y in pairs:
        require(x.compare_square(y, 1) == 0, "lost shallow unit pair")
    print("Exact: 250 points; 31,125 pair bounds; 129 specified unit pairs")


if __name__ == "__main__":
    main()
