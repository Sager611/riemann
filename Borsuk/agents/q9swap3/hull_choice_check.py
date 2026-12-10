"""All exterior flips and active rows for two exact anchor-locked gate attachments."""

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv

from chain_check import (
    GAP,
    T2,
    B,
    Box,
    C,
    Pair,
    add,
    d2,
    far_edges,
    label,
    rational,
    require,
    scale,
    sites,
    support,
)
from chain_check import I as Interval

COLOURS = tuple(range(9))
PAIRS: tuple[tuple[int, ...], ...] = ((), *combinations(COLOURS, 2))
NEG, POS = 13, 23  # active old gates, ordered by physical height
LOCKS = frozenset({0, 1, 2, 3, 5, 6})
COMMON = 4
Case = tuple[int, ...]


def attachment(sign: int) -> Box:
    """Exact six-anchor contact, then contract to make all bounds strict."""
    ell = Q(-1, 50)
    k = Q(3, 16) + C * C / 2 - C / 4
    t = (Q(1, 2) - k - (1 + 2 * C) * ell) / (2 * B)
    m = (1 - 6 * ell) / 2
    v = Interval.p(Q(1, 2) + ell - t*t - 3*ell*ell - m*m).sqrt()
    o = rational((Q(1, 8),) * 8 + (Q(0),))
    p = tuple(Interval.p(ell) if j in LOCKS else Interval.p(m) + (v if j == COMMON else -v) for j in range(8))
    r = Interval.p(Q(1, 10**9))
    return add(scale((*p, Interval.p(sign * t)), Interval.p(1)-r), scale(o, r))


def geometry() -> tuple[list[int], set[Pair]]:
    """Enclose all distances, and recompute the exact actual graph."""
    p = sites()
    e = far_edges(p, set())
    p.extend(attachment(s) for s in (-1, 1))
    initial = [min(support(z)) for z in p[:28]] + [label(z) for z in p[28:]]
    require(tuple(initial[28:]) == (COMMON, COMMON), "not two strict hue-4 locks")
    expect = (LOCKS | {18, 23}, LOCKS | {8, 13})
    for i in (28, 29):
        hits = set()
        for j in range(i):
            q = d2(p[j], p[i])
            require(0 < q.lo <= q.hi < 1, f"incompatible new pair {j},{i}")
            if q.lo > T2:
                hits.add(j)
                e.add((j, i))
            else:
                require(q.hi < GAP, f"unseparated near pair {j},{i}")
        require(hits == expect[i-28], "unexpected lock contacts")
    return initial, e


def components(ext: set[int], e: set[Pair], initial: list[int], pair: tuple[int, ...]) -> list[set[int]]:
    """List every unpinned component of the actual frozen graph for the pair."""
    left = {v for v in ext if initial[v] in pair}
    adjacent = {v: set[int]() for v in left}
    for i, j in e:
        if i in left and j in left:
            adjacent[i].add(j)
            adjacent[j].add(i)
    result = []
    while left:
        front = {left.pop()}
        cc = front.copy()
        while front:
            front = {v for u in front for v in adjacent[u] if v in left}
            cc.update(front)
            left.difference_update(front)
        if min(cc) >= 8:
            result.append(cc)
    return result


def enumerate_rows(initial: list[int], edges: set[Pair], include: Case, pair: tuple[int, ...]) -> tuple[set[Pair], int]:
    """Compute the actual post-flip lists and every allowed old row, for every flip."""
    vertices = set(range(28)) | set(include)
    e = {edge for edge in edges if set(edge) <= vertices}
    a = {v for i, j in e if initial[i] == initial[j] for v in (i, j)}
    require(a == {NEG, POS}, "activity changed across the comparison")
    exterior = vertices - a
    neigh = [{j if i == u else i for i, j in e if u in (i, j)} - a for u in (NEG, POS)]
    comps = components(exterior, e, initial, pair)
    answer: set[Pair] = set()
    for flags in product((False, True), repeat=len(comps)):
        f = initial.copy()
        for move, cc in zip(flags, comps, strict=True):
            if move:
                for u in cc:
                    f[u] = pair[1] if f[u] == pair[0] else pair[0]
        require(all(f[i] != f[j] for i, j in e if i in exterior and j in exterior), "illegal exterior flip")
        lists = [set(COLOURS) - {f[v] for v in ns} for ns in neigh]
        answer.update((i, j) for i in lists[0] for j in lists[1] if i != j)
    return answer, 1 << len(comps)


def main() -> None:
    """Show opposite no-swap channel preferences and exact joint repair modes."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    initial, edges = geometry()
    if argv[1:]:
        edges.remove((NEG, 29))
    cases: tuple[Case, ...] = ((), (28,), (29,), (28, 29))
    result: dict[Case, dict[tuple[int, ...], set[Pair]]] = {}
    total = 0
    for case in cases:
        result[case] = {}
        for pair in PAIRS:
            rows, count = enumerate_rows(initial, edges, case, pair)
            result[case][pair] = rows
            total += count
    # The singleton own-wing implication is tested only with no swaps.
    for u, case in enumerate(cases[1:3]):
        rows = {r for r in result[case][()] if COMMON in r}
        require(bool(rows) and all(r[u] == COMMON for r in rows), "singleton does not force its own wing's channel")
    require(all((5, 6) in rows for rows in result[28, 29].values()), "free alternate old row missing")
    supported = {p for p, rows in result[28, 29].items() if any(COMMON in r for r in rows)}
    require(supported == {(4, 7), (4, 8)}, "wrong pair set for the mandatory channel")
    for case, expected in zip(cases, (42, 36, 36, 30), strict=True):
        require(len(result[case][()]) == expected, "incorrect frozen old projection")
    print(f"Fixed cutoff: {len(edges)} far edges, {total} actual exterior assignments over four inputs and 37 options")
    print("Frozen projected rows: 42 / 36 / 36 / 30; all joint rows avoid 4")
    print("Joint with mandatory 4: exactly pairs (4,7) and (4,8); without mandate all 37 options")


if __name__ == "__main__":
    main()
