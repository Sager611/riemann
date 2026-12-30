"""Falsification: an explicit non-equivariant colouring of the 28-point graph."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ZERO = Q()
HALF = Q(1, 2)
Point = tuple[tuple[Q, ...], Q, str]


def verts(q: Q, u: Q) -> list[Point]:
    # x in Q^3 + Q^3/sqrt(3), only one summand nonzero
    result = []
    V = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    for sign in (-1, 1):
        for i, j in combinations(range(4), 2):
            v = tuple(Q(a + b, 4) for a, b in zip(V[i], V[j], strict=True))
            result.append(((*v, ZERO, ZERO, ZERO), sign * u, f"M{i}{j}{sign:+}"))
        for typ, w, t in [("N", -q, HALF), ("C", Q(".526"), Q(".2"))]:
            for i, v in enumerate(V):
                result.append(
                    ((ZERO, ZERO, ZERO, *(w * a for a in v)), sign * t, f"{typ}{i}{sign:+}")
                )
    return result


def conflict(x: Point, y: Point) -> bool:
    d = [a - b for a, b in zip(x[0], y[0], strict=True)]
    p = sum(t * t for t in d[:3]) + sum(t * t for t in d[3:]) / 3 + (x[1] - y[1]) ** 2 - 1
    v = 2 * sum(a * b for a, b in zip(d[:3], d[3:], strict=True))
    return (p >= 0 and v >= 0) or (v >= 0 and v * v >= 3 * p * p) or (p >= 0 and 3 * p * p >= v * v)


def paint(points: list[Point], group: list[int]) -> list[int] | None:
    n = len(points)
    g = [{j for j in range(n) if conflict(x, points[j])} for x in points]
    colours = [-1] * n

    def solve(left: set[int]) -> bool:
        if not left:
            return True
        i = max(left, key=lambda j: (len({colours[a] for a in g[j]}), len(g[j] & left)))
        orbit = [i, group[i]]
        for c in range(5):
            if any(colours[a] == c for v in orbit for a in g[v]) or orbit[1] in g[i]:
                continue
            for v in orbit:
                colours[v] = c
            if solve(left - set(orbit)):
                return True
            for v in orbit:
                colours[v] = -1
        return False

    if not solve(set(range(n))):
        return None
    assert all(colours[i] != colours[j] for i in range(n) for j in g[i])
    return colours


if __name__ == "__main__":
    for q, u in [(".258", ".258"), (".2693496", ".2224568")]:
        pts = verts(Q(q), Q(u))
        out = paint(pts, list(range(28)))
        expected = [
            0,
            0,
            0,
            1,
            1,
            1,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            2,
            2,
            2,
            1,
            1,
            1,
            1,
            2,
            2,
            2,
            2,
            2,
            2,
            2,
        ]
        assert out is not None
        assert all(
            expected[i] != expected[j]
            for i, j in combinations(range(28), 2)
            if conflict(pts[i], pts[j])
        )
        print(q, "exact three-colouring PASS", flush=True)
