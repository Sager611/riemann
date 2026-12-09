"""Exact stop screen for mixed harmonic lifts at raw diameter cap 1."""

# ruff: noqa: INP001
from itertools import combinations
from sys import stdout

from adaptive import pure_axis
from fans import Edge, require
from harmonic import STRETCH, TILTS, points
from loans import neighbours
from skew import Position, _d2, _integers, _owner, _sq
from third import Instance


def _rotate_b(p: Position, n: int) -> Position:
    a, b, c, d = p
    for _ in range(n):
        c, d = (16 * c - 10 * d) / 14, (10 * c + 6 * d) / 14  # cos(delta)=11/14
    return a, b, c, d


def _main() -> None:
    base = points(STRETCH, TILTS[0])
    pool = tuple(sorted({_rotate_b(p, n) for p in base[3:] for n in range(3)}))
    scale, rows = _integers(base[:3] + pool)
    top = scale * scale
    ids = tuple(i for i, p in enumerate(rows[3:]) if 16 * _sq(p[2:]) > top)
    pts = tuple(rows[i + 3] for i in ids)
    own = tuple(_owner(pool[i]) for i in ids)
    require(None not in own, "strict owners")
    require(
        all(10**6 * _d2(p, w) < 998001 * top for p in pts for w in rows[:3]),
        "actual lists",
    )
    edges: set[Edge] = set()
    bad = 0
    for i, j in combinations(range(len(pts)), 2):
        q = _d2(pts[i], pts[j])
        if q > top:
            bad += 1
        elif 10**6 * q >= 998001 * top:
            edges.add((i, j))
    ins = Instance(
        pts,
        edges,
        tuple(j for j in own if j is not None),
        neighbours(edges, len(pts)),
        (frozenset(range(5)),) * len(pts),
    )
    require(pure_axis(ins), "one common axis for every admissible raw-scale subset")
    stdout.write(
        f"pure axis on pool: {len(pts)} patch, {len(edges)} far, {bad} too long\n",
    )


if __name__ == "__main__":
    _main()
