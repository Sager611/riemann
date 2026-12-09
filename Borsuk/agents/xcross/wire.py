"""Exact geometry and colouring checks for the 21-point two-short-wire barrier."""

# ruff: noqa: INP001
from itertools import combinations, product
from sys import stdout

from check import R1, T2, _d2, _need
from selective import SCALE, Row, _dist2, _orbit, _short, _sq

# Basis (p0,p1,f0,f1)/SCALE. Rows: Z, Z', A, B, C, D.
BASE: tuple[Row, ...] = (
    (100, 0, 86732519, -22568011),
    (-100, -100, 86732612, -22567872),
    (71527502, -14226399, -17326818, 49942510),
    (-42984533, 14011234, -90126842, -80525846),
    (42984533, 56995767, 28922908, 96451199),
    (-71527502, -85753901, -69347099, -27389829),
)
OWN = (0, 2, 0, 1, 1, 2)
V2 = (0, 2, 3, 1, 3, 4, 3, 3, 1, 2, 4, 0, 4, 4, 2, 3, 0, 1)
PLE_WITH_COVER = (1, 1, 0, 2, 1, 2, 4, 4, 1, 0, 2, 0, 3, 3, 2, 3, 0, 1)
PHASES = range(3)
SHARED = frozenset((3, 4))
type Edge = tuple[int, int]
type Lists = tuple[frozenset[int], ...]


def _model(base: tuple[Row, ...] = BASE) -> tuple[Lists, Lists, set[Edge], set[Edge]]:
    _need(len(base) == len(OWN), "six orbit representatives")
    contacts = _orbit((SCALE, 0, 0, 0))
    orbits = tuple(_orbit(p) for p in base)
    pts = tuple(orbits[k][i] for i, k in product(PHASES, range(len(base))))
    n = len(pts)
    full = contacts + pts
    _need(len(set(full)) == len(full), "distinct points")
    den = 3 * SCALE**2
    _need(all(_sq(a, b) + _sq(c, d) < den * R1 for a, b, c, d in pts), "ball")
    _need(all(_dist2(p, q) <= den for p, q in combinations(full, 2)), "diameter")
    _need(all(_dist2(p, q) == den for p, q in combinations(contacts, 2)), "contacts")
    _need(all(16 * _sq(c, d) > den for _, _, c, d in pts), "patch depth")
    edges = {
        (j, k) for j, k in combinations(range(n), 2)
        if _dist2(pts[j], pts[k]) >= den * T2
    }
    short = {(j, k) for j, k in edges if _short(pts[j], pts[k])}
    lists: list[frozenset[int]] = []
    owners: list[frozenset[int]] = []
    for i in PHASES:
        v = len(base) * i
        for k, c in enumerate(OWN):
            p = pts[v + k]
            owner = (i + c) % len(PHASES)
            ds = [_dist2(p, q) for q in contacts]
            _need(all(ds[j] > ds[owner] for j in PHASES if j != owner), "strict owner")
            owners.append(SHARED | {owner})
            lists.append(SHARED | {j for j in PHASES if ds[j] < den * T2})
        for a, b in ((0, 2), (3, 4), (1, 5)):
            _need((v + a, v + b) in edges, "same-owner wire edge")
        for a, b in ((2, 3), (4, 5)):
            _need((v + a, v + b) in short, "short wire edge")
        for a in (0, 1):
            p = pts[v + a]
            _need(_sq(p[0], p[1]) < den * _d2(R1), "shallow roots")
    for i, j in combinations(PHASES, 2):
        for a, b in product((0, 1), repeat=2):
            e = (len(base) * i + a, len(base) * j + b)
            _need(e in edges, "root tripartite edge")
    return tuple(owners), tuple(lists), edges, short


def _colouring(
    values: tuple[int, ...], allowed: Lists, edges: set[Edge], cover: set[Edge],
) -> None:
    _need(all(c in ok for c, ok in zip(values, allowed, strict=True)), "list")
    _need(all(values[i] != values[j] for i, j in edges), "monochromatic far pair")
    _need(
        all(values[i] not in SHARED or values[j] not in SHARED for i, j in cover),
        "uncovered short pair",
    )


if __name__ == "__main__":
    own, actual, far, shorts = _model()
    _colouring(V2, own, far, set())
    _colouring(PLE_WITH_COVER, actual, far, shorts)
    stdout.write(f"21 exact points: 3 wires, 6 shallow roots, {len(far)} far pairs\n")
    stdout.write("V2 without cover; frozen-list colouring with full short cover: OK\n")
