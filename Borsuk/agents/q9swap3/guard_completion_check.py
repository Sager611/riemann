"""A short guard changes actual activity and admits a formerly impossible old row."""

from fractions import Fraction as Q
from itertools import product
from sys import argv

from chain_check import (
    T2,
    Box,
    Pair,
    add,
    anchor,
    d2,
    far_edges,
    label,
    require,
    scale,
    sites,
    support,
)
from chain_check import I as Interval
from hull_choice_check import COLOURS, NEG, PAIRS, POS, attachment, components

LONG, LOCK, SHORT = 28, 29, 30


def fixture(*, mutate: bool) -> tuple[list[int], set[Pair]]:
    """Check all edges for the old long ray, the lock and an optional short ray."""
    pts = sites()
    e = far_edges(pts, set())
    p = pts[POS]

    def ray(t: Q) -> Box:
        return add(scale(p, Interval.p(1-t)), scale(anchor(4), Interval.p(t)))

    pts.extend((ray(Q(9, 10**8)), attachment(-1), ray(Q(8, 10**8) if mutate else Q(1, 10**9))))
    initial = [min(support(z)) for z in pts[:28]] + [label(z) for z in pts[28:]]
    for i in range(28, len(pts)):
        for j in range(i):
            d = d2(pts[j], pts[i])
            require(0 < d.lo <= d.hi < 1, "incompatible guard fixture")
            if d.lo > T2:
                e.add((j, i))
            else:
                require(d.hi < T2, "ambiguous guard fixture edge")
    require((NEG, LONG) in e and (LOCK, SHORT) in e and (LONG, LOCK) not in e, "the short ray did not activate the lock")
    return initial, e


def project(initial: list[int], edges: set[Pair], vertices: set[int], pair: tuple[int, ...]) -> set[Pair]:
    """Enumerate every exterior assignment and every projected row on the two old sites."""
    e = {(i, j) for i, j in edges if {i, j} <= vertices}
    a = {u for i, j in e if initial[i] == initial[j] for u in (i, j)}
    require(a == ({NEG, POS, LOCK, SHORT} if SHORT in vertices else {NEG, POS}), "wrong activity at the guard comparison")
    f = vertices - a
    bits = components(f, e, initial, pair)
    ar = [NEG, POS, *sorted(a - {NEG, POS})]
    li = [[j if i == u else i for i, j in e if u in (i, j) and ({i, j} - {u}) <= f] for u in ar]
    internal = {(ar.index(i), ar.index(j)) for i, j in e if {i, j} <= a}
    signatures: set[tuple[frozenset[int], ...]] = set()
    for row in product((False, True), repeat=len(bits)):
        exterior = initial.copy()
        for b, cc in zip(row, bits, strict=True):
            if b:
                for u in cc:
                    exterior[u] = pair[1] if exterior[u] == pair[0] else pair[0]
        require(all(exterior[i] != exterior[j] for i, j in e if {i, j} <= f), "illegal frozen row")
        signatures.add(tuple(frozenset(COLOURS) - {exterior[j] for j in ns} for ns in li))
    return {(x[0], x[1]) for lists in signatures for x in product(*lists) if all(x[i] != x[j] for i, j in internal)}


def main() -> None:
    """The padded no-swap projection strictly grows for one actual lock."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    initial, edges = fixture(mutate=bool(argv[1:]))
    before, after = ({p: project(initial, edges, set(range(n)), p) for p in PAIRS} for n in (30, 31))
    require(before[()] < after[()], "no-swap projection did not grow strictly")
    require((5, 4) not in before[()] and (5, 4) in after[()], "the promoted lock did not free the old gate entry")
    require({p for p in PAIRS if (5, 4) in before[p]} == {(4, 7), (4, 8)}, "wrong original exterior pair set")
    require(all((5, 4) in rows for rows in after.values()), "no-swap guard repair missing")
    print(f"Long ray is frozen; short ray activates lock: old no-swap projections {len(before[()])} -> {len(after[()])}")
    print("Old row (5,4): only two pairs before; all 37 options after padding")


if __name__ == "__main__":
    main()
