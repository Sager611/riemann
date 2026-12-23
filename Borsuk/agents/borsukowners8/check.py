"""Exact geometry and fixed abstract controls; no graph search pool."""
from fractions import Fraction as Q
from itertools import combinations
from sys import stdout

Point = tuple[Q, ...]
Graph = tuple[frozenset[int], ...]
ZERO = (Q(0),) * 6
WEIGHTS = (Q(1, 2),) * 6 + (Q(1, 7), Q(1), Q(1, 84))
BASIS = tuple(tuple(Q(int(i == j)) - Q(1, 6) for i in range(6)) for j in range(6))
Y_POS = tuple(p + (Q(0),) * 3 for p in BASIS)
Y = tuple(p for p in Y_POS[:5] for _ in range(2)) + Y_POS[5:]
CYCLE = range(3)
Y_IDS = range(4, 15)
TOTAL = 19
PALETTE = 9


def _need(ok: bool, why: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(why)


def _sq(p: Point, q: Point, weights: Point = WEIGHTS) -> Q:
    return sum((s * (a - b) ** 2 for s, a, b in zip(weights, p, q, strict=True)), Q(0))


def _normal(u: Q, v: Q, w: Q) -> Point:
    return (*ZERO, u, v, w)


A = (_normal(Q(0), Q(0), Q(7)), _normal(Q(14, 13), Q(0), Q(77, 13)),
     _normal(Q(0), Q(56, 199), Q(1295, 199)), _normal(Q(-14, 13), Q(0), Q(77, 13)))


def _graph(n: int, edges: set[tuple[int, int]]) -> Graph:
    return tuple(frozenset(j for j in range(n) if (min(i, j), max(i, j)) in edges)
                 for i in range(n))


def _induced(g: Graph, ids: tuple[int, ...]) -> Graph:
    return _graph(len(ids), {(i, j) for i, j in combinations(range(len(ids)), 2)
                            if ids[j] in g[ids[i]]})


def colour(g: Graph, k: int) -> tuple[int, ...] | None:
    """Exhaust fresh/used colours up to permutation, with saturation ordering."""
    paint = [-1] * len(g)

    def visit(unset: set[int], used: int) -> bool:
        if not unset:
            return True

        def forbidden(v: int) -> set[int]:
            return {paint[w] for w in g[v] if paint[w] >= 0}

        v = max(unset, key=lambda x: (len(forbidden(x)), len(g[x]), -x))
        denied = forbidden(v)
        for c in range(min(used + 1, k)):
            if c not in denied:
                paint[v] = c
                if visit(unset - {v}, max(used, c + 1)):
                    return True
        paint[v] = -1
        return False

    return tuple(paint) if visit(set(range(len(g))), 0) else None


def _witness(g: Graph, k: int) -> tuple[int, ...]:
    paint = colour(g, k)
    if paint is None:
        msg = "missing colouring witness"
        raise ValueError(msg)
    _need(max(paint) < k and all(paint[i] != paint[j] for i, row in enumerate(g)
                                 for j in row), "invalid colouring witness")
    return paint


def loans(
    g: Graph, complete: tuple[int, ...], owners: tuple[int, ...],
) -> list[tuple[int, ...]]:
    """All options that keep one short port class and use three background colours."""
    live: list[tuple[int, ...]] = []
    for k in range(len(owners) + 1):
        for take in combinations(owners, k):
            keep = set(owners).difference(take)
            if any(j in g[i] for i, j in combinations(keep, 2)):
                continue
            if colour(_induced(g, complete + take), 3) is not None:
                live.append(take)
    return live


def _verify_y(g: Graph) -> None:
    _need(all(any(j in g[i] for i, j in combinations(t, 2))
             for t in combinations(range(4, 15), 3)), "Y independence")


def _geometric(i: int, *, star: bool) -> None:
    part = tuple(c / 2 for c in BASIS[i])
    b = (*part, Q(0), Q(1, 2), Q(7, 2))
    c = (*part, Q(0), Q(-1, 2), Q(7, 2))

    def leaf(t: Q) -> Point:
        h = 14 * t / (1 + 19 * t * t)
        return (*part, h, c[7] + h * t, c[8] - 12 * h * t)

    extra = (b, c, leaf(Q(1, 20)), leaf(Q(-1, 20))) if star else (b, c, A[0], A[1])
    points = A + Y + extra
    _need(len(points) == TOTAL, "label count")
    det = 2 * A[1][6] * A[2][7] * (A[1][8] - A[0][8])
    _need(det != 0, "anchor determinant")
    _need(all(sum(p[:6]) == 0 for p in points), "eight-dimensional space")
    dist = {(u, v): _sq(points[u], points[v]) for u, v in combinations(range(TOTAL), 2)}
    _need(all(d <= 1 for d in dist.values()), "diameter")
    g = _graph(TOTAL, {e for e, d in dist.items() if d == 1})
    _verify_y(g)
    owners = tuple(range(15, 19 if star else 17))
    complete = tuple(v for v in range(TOTAL) if v not in owners and v not in Y_IDS)
    p = frozenset((4, 5) if i == 0 else (14,))
    for j, v in enumerate(owners):
        row = tuple(1 - dist[y, v] for y in range(4, 15))
        _need(row == tuple(1 - dist[y, 15] for y in range(4, 15)), "identical rows")
        mask = p if i == 0 else p | {4 + j}
        _need(frozenset(y for y in range(4, 15) if y not in g[v]) == p <= mask,
             "actual versus allowed holes")
    _need(all(all(y in g[v] for y in range(4, 15)) for v in complete), "zero rows")
    _need(all(v in g[15] for v in owners[1:])
         and not any(w in g[v] for v, w in combinations(owners[1:], 2)), "exact star")
    if star:
        _need(len(set(extra)) == len(extra), "distinct owners")
    remaining = tuple(v for v in range(4, 15) if v not in p)
    _need(colour(_induced(g, remaining), 5) is not None, "untouched nonedge matching")
    options = loans(g, complete, owners)
    witness = _witness(g, PALETTE)
    _need((15,) in options, "centre loan exists")
    stdout.write(f"real {tuple(sorted(p))}, {len(owners)} owners: "
                 f"loans={options}; colours={witness}\n")


def _triangle_real() -> None:
    weights = (*WEIGHTS[:6], Q(1, 3), Q(1), Q(1))

    def anchor(eps: Q) -> Point:
        t = Q(5, 12) / (Q(19, 48) + eps**2)
        return _normal(1 - t, eps * t, Q(1, 2) + t / 4)

    a0 = anchor(Q(0))
    a = (a0, _normal(-a0[6], a0[7], a0[8]), anchor(Q(1, 20)), anchor(Q(-1, 20)))
    det = 2 * a0[6] * (a[2][7] - a[3][7]) * (a[2][8] - a0[8])
    _need(det != 0, "triangle-control anchor determinant")
    part = tuple(c / 2 for c in BASIS[0])
    rays = ((Q(1), Q(0)), (Q(-1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2)))
    owners = tuple((*part, u, v, Q(1, 4)) for u, v in rays)
    points = a + Y + owners + (a0,)
    dist = {(u, v): _sq(points[u], points[v], weights)
            for u, v in combinations(range(TOTAL), 2)}
    _need(all(d <= 1 for d in dist.values()), "triangle-control diameter")
    g = _graph(TOTAL, {e for e, d in dist.items() if d == 1})
    _verify_y(g)
    complete = (0, 1, 2, 3, 18)
    _need(all(all(y in g[v] for y in Y_IDS) for v in complete), "zero rows")
    group = (15, 16, 17)
    _need(all(v in g[u] for u, v in combinations(group, 2)), "owner triangle")
    row = (Q(1, 2), Q(1, 2), *ZERO, *ZERO[:3])
    _need(all(tuple(1 - dist[y, v] for y in Y_IDS) == row for v in group),
          "identical pair rows")
    options = loans(g, complete, group)
    witness = _witness(g, PALETTE)
    _need(bool(options), "triangle loan exists")
    stdout.write(f"real owner triangle: loans={options}; colours={witness}\n")


def _abstract_negative() -> None:
    a = range(4)
    ys = range(4, 15)
    e = set(combinations(CYCLE, 2))
    e |= {(v, y) for v in a for y in ys}
    e |= {(y, z) for y, z in combinations(ys, 2) if Y[y - 4] != Y[z - 4]}
    e |= {(y, v) for y in range(6, 15) for v in (15, 16)}
    e |= {(v, w) for v in CYCLE for w in (15, 16, 17, 18)}
    e |= {(15, 16)} | {(y, v) for y in ys for v in (17, 18)}
    g = _graph(TOTAL, e)
    _verify_y(g)
    clique = (*CYCLE, 6, 8, 10, 12, 14, 15, 16)
    _need(all(v in g[u] for u, v in combinations(clique, 2)), "literal K10")
    complete = (*a, 17, 18)
    _need(not loans(g, complete, (15, 16)), "both background choices blocked")
    _need(colour(g, PALETTE) is None and colour(g, PALETTE + 1) is not None, "chi=10")
    stdout.write(f"abstract repeated pair: loans=[]; chi=10; clique={clique}\n")


def _partial_negative() -> None:
    short = {(0, 1), (1, 2), (2, 3), (4, 5), (6, 7), (8, 9), (1, 11), (2, 11)}
    g = _graph(12, set(combinations(range(12), 2)) - short)
    _need(colour(_induced(g, tuple(range(11))), 6) is not None, "Y six-colourable")
    _need(colour(g, 6) is None and colour(g, 7) is not None, "middle edge unloanable")
    stdout.write("partial abstract P4: middle edge in no maximum matching; chi=7\n")


if __name__ == "__main__":
    _geometric(0, star=False)
    _geometric(5, star=False)
    _geometric(0, star=True)
    _triangle_real()
    _abstract_negative()
    _partial_negative()
