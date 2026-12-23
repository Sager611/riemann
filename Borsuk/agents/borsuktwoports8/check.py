"""Exact geometry and unrestricted colouring controls for two active ports."""

# ruff: noqa: T201

from fractions import Fraction as Q
from itertools import combinations
from math import comb

type Point = tuple[Q, ...]
type Triple = tuple[Q, Q, Q]
type Edge = tuple[int, int]
type Graph = tuple[frozenset[int], ...]

A = (0, 1, 2, 3)
Y = tuple(range(4, 15))
B = (15, 16, 17, 18)
V = A + Y + B
P = (15, 16)
R = (17, 18)
SITES = (0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5)
HOLE_LIMIT = 2
RADIUS = Q(7, 12)
NORTH = (Q(0), Q(0), Q(2))
WEIGHTS = (Q(1, 2),) * 6 + (Q(1), Q(1), Q(7, 48))


def _need(ok: bool, why: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(why)


def _graph(edges: set[Edge]) -> Graph:
    return tuple(
        frozenset(b if a == v else a for a, b in edges if v in (a, b)) for v in V
    )


def _colour(g: Graph, vertices: tuple[int, ...], limit: int) -> dict[int, int] | None:
    c: dict[int, int] = {}
    retained = frozenset(vertices)

    def visit(used: int) -> bool:
        if len(c) == len(vertices):
            return True
        v = max(
            (v for v in vertices if v not in c),
            key=lambda v: (
                len({c[u] for u in g[v] if u in c}), len(g[v] & retained), -v,
            ),
        )
        blocked = {c[u] for u in g[v] if u in c}
        for t in range(min(limit, used + 1)):
            if t not in blocked:
                c[v] = t
                if visit(max(used, t + 1)):
                    return True
                del c[v]
        return False

    if not visit(0):
        return None
    _need(
        all(c[v] != c[w] for v, w in combinations(vertices, 2) if w in g[v]),
        "colour witness",
    )
    return c


def _loans(g: Graph) -> tuple[Edge, ...]:
    return tuple((v, w) for v in P for w in R if _colour(g, (*A, v, w), 3) is not None)


def _supports(g: Graph) -> tuple[frozenset[int], ...]:
    _need(all(set(Y) <= g[v] for v in A), "complete anchor-Y join")
    _need(
        all(v in g[u] or w in g[u] or w in g[v] for u, v, w in combinations(Y, 3)),
        "Y alpha",
    )
    _need(P[1] in g[P[0]] and R[1] in g[R[0]], "same-port unit pairs")
    return tuple(frozenset(Y) - g[b] for b in B)


def _site(i: int) -> Point:
    return tuple(Q(int(j == i)) - Q(1, 6) for j in range(6))


def _anchor(x: Q, y: Q) -> Triple:
    s = x * x + y * y
    u = 2 * RADIUS / (RADIUS + s)
    return u * x, u * y, 2 * (RADIUS - s) / (RADIUS + s)


def _positive(*, singleton: bool) -> None:
    anchors = (NORTH, _anchor(Q(1, 10), Q(0)),
               _anchor(Q(0), Q(1, 10)), _anchor(Q(-1, 10), Q(0)))
    det = 2 * anchors[1][0] * anchors[2][1] * (anchors[1][2] - NORTH[2])
    _need(det != 0, "anchor affine rank")
    i, j = 0, 5 if singleton else 1
    v = tuple(x / 2 for x in _site(i))
    w = tuple(x / 2 for x in _site(j))
    points = (
        *((Q(0),) * 6 + a for a in anchors),
        *(_site(t) + (Q(0),) * 3 for t in SITES),
        (*v, Q(1, 2), Q(0), Q(1)), (*v, Q(-1, 2), Q(0), Q(1)),
        (*w, Q(0), Q(1, 2), Q(1)), (*w, Q(0), Q(-1, 2), Q(1)),
    )
    _need(all(sum(p[:6]) == 0 for p in points), "eight-dimensional space")
    dist = {
        (a, b): sum(
            (s * (p - q) ** 2
             for s, p, q in zip(WEIGHTS, points[a], points[b], strict=True)),
            Q(0),
        )
        for a, b in combinations(V, 2)
    }
    _need(len(dist) == comb(len(V), 2) and max(dist.values()) == 1, "diameter")
    g = _graph({e for e, d in dist.items() if d == 1})
    supports = _supports(g)
    port1 = frozenset({4, 5})
    port2 = frozenset({14}) if singleton else frozenset({6, 7})
    allowed2 = port2 | {4} if singleton else port2
    allowed = (port1, port1, allowed2, allowed2)
    _need(supports == (port1, port1, port2, port2), "exact active supports")
    _need(
        all(a <= m and len(m) <= HOLE_LIMIT
            for a, m in zip(supports, allowed, strict=True)),
        "allowed supports",
    )
    _need(
        bool(port1 & allowed2) == singleton and not (port1 & port2),
        "mask overlap versus active overlap",
    )
    c = _colour(g, V, 9)
    loans = _loans(g)
    _need(c is not None and len(loans) == len(P) * len(R), "positive repairs")
    print(
        f"positive: singleton={singleton} active={tuple(map(sorted, supports))} "
        f"allowed={tuple(map(sorted, allowed))} det={det} max_d2={max(dist.values())}",
    )
    print(f"unit_edges={sorted(e for e, d in dist.items() if d == 1)}")
    print(f"loans={loans} colours={c}")


def _negative() -> None:
    ports = (frozenset({4, 5}), frozenset({4, 5}), frozenset({6, 7}), frozenset({6, 7}))
    edges = {
        (0, 1), (0, 2), (1, 2), (0, 3), P, R, (15, 17),
        (0, 15), (3, 15), (0, 17), (3, 17),
        (0, 16), (1, 16), (2, 16), (0, 18), (1, 18), (2, 18),
    }
    edges |= {(a, y) for a in A for y in Y}
    edges |= {(u, v) for u, v in combinations(Y, 2) if SITES[u - 4] != SITES[v - 4]}
    edges |= {(y, b) for b, p in zip(B, ports, strict=True) for y in Y if y not in p}
    g = _graph(edges)
    _need(_supports(g) == ports, "abstract ports")
    _need(not _loans(g) and _colour(g, V, 9) is None, "abstract negative")
    c = _colour(g, V, 10)
    _need(c is not None, "abstract 10-colourability")
    first = (1, 2, 16)
    second = (3, 15, 17)
    _need(not (set(first) & set(second)) and set(first + second) <= g[0], "anchor link")
    _need(
        all(v in g[u] for cycle in (first, second) for u, v in combinations(cycle, 2)),
        "odd cycles",
    )
    print(f"abstract negative: chi=10 loans=() colours={c}")
    print(f"forbidden disjoint triangles in link of 0: {first}, {second}")


if __name__ == "__main__":
    _positive(singleton=False)
    _positive(singleton=True)
    _negative()
    print("OK")
