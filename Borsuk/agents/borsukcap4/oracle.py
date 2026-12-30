"""Exact finite tests for height thresholds and tilt repairs."""

import json

from all import decode
from exact import CONTACTS, ROOT, Q, Vec, combinations, dist, dot, pair


def examples():
    p, x, *_ = decode(ROOT / "all.json")
    yield "all", p, p + x
    for i in range(3):
        _, data, _ = json.loads((ROOT / f"blocker{i}.json").read_text())
        yield f"blocker{i}", CONTACTS, CONTACTS + [v for row in data for v in pair(row)]


def owner(p: list[Vec], x: Vec) -> int:
    return max(range(4), key=lambda j: dot(p[j], x))


def cuts(p: list[Vec], x: list[Vec], t: Q = Q(1)):
    own = [owner(p, v) for v in x]
    edges = [(i, j) for i, j in combinations(range(len(x)), 2) if dist(x[i], x[j]) >= t * t]
    for sign in (-1, 1):
        h = [sign * v[3] for v in x]
        limits = [
            min((max(h[i], h[j]) for i, j in edges if own[i] == own[j] == k), default=Q(2))
            for k in range(4)
        ]
        bad = [(i, j) for i, j in edges if h[i] >= limits[own[i]] and h[j] >= limits[own[j]]]
        if not bad:
            return sign, limits
    return None


if __name__ == "__main__":
    for name, p, x in examples():
        print(name, [bool(cuts(p, x, Q(t, 10000))) for t in (9500, 9700, 9900, 9990, 9998, 10000)])
