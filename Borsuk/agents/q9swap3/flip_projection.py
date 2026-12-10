"""Eliminate every common-pair flip bit by exact unary/binary forbidden assignments."""

from dataclasses import dataclass
from itertools import combinations, product
from sys import argv
from typing import TypeAlias

from chain_check import BASE, Pair, require

Request: TypeAlias = tuple[int, int]
Clause: TypeAlias = tuple[Request, Request]
NONE: tuple[int, ...] = ()
PALETTE = tuple(range(9))


@dataclass(frozen=True)
class Projection:
    """Forbidden active requests and complete flip reconstruction."""

    active: frozenset[int]
    unary: frozenset[Request]
    binary: frozenset[Clause]
    forced_flip: tuple[tuple[frozenset[int], frozenset[Request]], ...]

    def blocks(self, requests: frozenset[Request]) -> bool:
        """Test the projected constraints on a partial or complete colour row."""
        return bool(self.unary & requests) or any(a in requests and b in requests for a, b in self.binary)


def project(initial: tuple[int, ...], edges: set[Pair], anchors: frozenset[int], pair: tuple[int, ...]) -> Projection:
    """Compute exact constraints from the graph at a fixed cutoff, not role samples."""
    n = len(initial)
    require(all(c in BASE for c in initial), "invalid initial labels")
    require(all(0 <= i < j < n for i, j in edges), "invalid edge")
    require(all(0 <= i < n for i in anchors), "invalid anchor")
    require(pair == NONE or (len(pair) == 2 and pair[0] < pair[1] and set(pair) <= set(PALETTE)), "invalid pair")
    neighbours: list[set[int]] = [set() for _ in initial]
    active: set[int] = set()
    unary: set[Request] = set()
    binary: set[Clause] = set()
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
        if initial[i] == initial[j]:
            active.update((i, j))
    for i in active & anchors:
        unary.update((i, c) for c in PALETTE if c != initial[i])
    for i, j in edges:
        ai, aj = i in active, j in active
        if ai and aj:
            binary.update(((i, c), (j, c)) for c in PALETTE)
        if ai != aj:
            a, f = (i, j) if ai else (j, i)
            if initial[f] not in pair:
                unary.add((a, initial[f]))
    remaining = {i for i, c in enumerate(initial) if i not in active and c in pair}
    flip = []
    while remaining:
        root = remaining.pop()
        todo = [root]
        component = {root}
        avoid: set[Request] = set()
        avoid_flipped: set[Request] = set()
        while todo:
            f = todo.pop()
            hue = initial[f]
            more = neighbours[f] & remaining
            todo.extend(more)
            component.update(more)
            remaining.difference_update(more)
            avoid.update((a, hue) for a in neighbours[f] & active)
            swapped = pair[1] if hue == pair[0] else pair[0]
            avoid_flipped.update((a, swapped) for a in neighbours[f] & active)
        if component & anchors:
            unary.update(avoid)
        else:
            binary.update(product(avoid, avoid_flipped))
            flip.append((frozenset(component), frozenset(avoid)))
    return Projection(frozenset(active), frozenset(unary), frozenset(binary), tuple(flip))


def lift(p: Projection, initial: tuple[int, ...], pair: tuple[int, ...], requests: frozenset[Request]) -> tuple[int, ...]:
    """Reconstruct the unique minimal set of forced flips for a valid active row."""
    require(len(requests) == len(p.active) and {i for i, _ in requests} == p.active, "active row is incomplete")
    require(all(c in PALETTE for _, c in requests) and not p.blocks(requests), "projected row violates a clause")
    row = list(initial)
    for v, c in requests:
        row[v] = c
    for comp, avoid in p.forced_flip:
        if requests & avoid:
            for v in comp:
                row[v] = pair[1] if initial[v] == pair[0] else pair[0]
    return tuple(row)


def explicit(initial: tuple[int, ...], edges: set[Pair], pins: frozenset[int], p: Projection,
             pair: tuple[int, ...], requests: frozenset[Request]) -> bool:
    """Independent brute-force validation, not used by projection."""
    active = dict(requests)
    domains = [((active[i],) if i in p.active else pair if c in pair and i not in pins else (c,))
               for i, c in enumerate(initial)]
    return any(all(row[i] != row[j] for i, j in edges) and all(row[i] == initial[i] for i in pins)
               for row in product(*domains))


def main() -> None:
    """Replay all active rows for every pair on two graphs; demand mutant failure."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    initial, edges = (0, 0, 1, 2, 1), {(0, 1), (0, 2), (1, 2), (2, 3), (3, 4)}
    count = 0
    for pins, pair in product((frozenset(), frozenset({4})), (NONE, *combinations(PALETTE, 2))):
        p = project(initial, edges, pins, pair)
        if not pins and pair == (1, 2):
            one, two = (0, 1), (1, 2)
            require(not p.blocks(frozenset({one})) and not p.blocks(frozenset({two})), "entries not independently reachable")
            if argv[1:]:
                p = Projection(p.active, p.unary, frozenset(((0, c), (1, c)) for c in PALETTE), p.forced_flip)
            require(p.blocks(frozenset({one, two})), "lost a joint prohibition across the flip component")
        require(p.active == {0, 1}, "initial activity mismatch")
        for c, d in product(PALETTE, repeat=2):
            rq = frozenset({(0, c), (1, d)})
            require(p.blocks(rq) != explicit(initial, edges, pins, p, pair, rq), "projection and brute-force disagreement")
            if not p.blocks(rq):
                row = lift(p, initial, pair, rq)
                require(all(row[i] != row[j] for i, j in edges) and all(row[i] == initial[i] for i in pins), "bad lifted colouring")
            count += 1
    print(f"Flip projection: {count} rows agree with exhaustive exterior assignments")


if __name__ == "__main__":
    main()
