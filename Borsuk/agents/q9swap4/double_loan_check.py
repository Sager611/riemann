"""Exact double-loan paths with optional opposite-wing/full low-label blockers."""

from fractions import Fraction as Q
from itertools import product
from sys import argv

from chain_check import Box, Pair, fixture, require, sites, support
from hull_choice_check import PAIRS, components
from neutral_trap_geometry import traps
from path_check import placement, ray
from port_check import choose, contraction, lists_for

PI = (0, 1, 2, 3, 6, 7, 4, 5)
BLOCKS = ((30, 31, 32), (47, 48, 49))
PORTS = ((9, 20), (10, 19))
FIRST = tuple(range(30, 47))
SECOND = tuple(range(47, 64))


def move(p: Box) -> Box:
    return (*(p[i] for i in PI), p[8])


def neighbours(edges: set[Pair], v: int) -> set[int]:
    return {j if i == v else i for i, j in edges if v in (i, j)}


def active_set(initial: tuple[int, ...], edges: set[Pair]) -> set[int]:
    return {v for i, j in edges if initial[i] == initial[j] for v in (i, j)}


def test_low_loans(
    initial: tuple[int, ...], e: set[Pair], f: set[int], base: dict[int, int], extra: dict[int, int],
) -> None:
    """Project the synchronized-shore slice, then test unrestricted low loans with actual flips."""
    a = (*BLOCKS[0], *BLOCKS[1])
    layers = tuple(v for ports in PORTS for v in ports)
    old = sites()
    domains = [support(old[p]).intersection(range(4)) for p in layers]
    feasible = [set[int](), set[int]()]
    joint_low = False
    for colours in product(*domains):
        row = base | dict(zip(layers, colours, strict=True))
        row.update({28: row[9], 29: row[10]})
        if any(row[i] == row[j] for i, j in e if i not in a and j not in a):
            continue
        joint_low |= choose(row, e, a) is not None
        ls = lists_for(row, e, a)
        for block, (_, _, w) in enumerate(BLOCKS):
            left, middle, leaf = ls[3*block:3*block+3]
            if initial[w] in leaf:
                if 8 in left and 0 in middle:
                    feasible[block].add(-1)  # the repeat u has negative height
                if 0 in left and 8 in middle:
                    feasible[block].add(1)
    if len(extra) == 2:
        require(feasible == [{-1}, {1}] and joint_low, "incorrect opposite-wing projections")
        row = base | {20: 2, 10: 1, 29: 1}
        completion = (8, 0, 4, 0, 8, 6)
        full = row | dict(zip(a, completion, strict=True))
        require(all(full[i] != full[j] for i, j in e), "opposite shores do not glue")
        for p, loans, paths in (
            (9, {9: 1, 10: 1, 28: 1, 29: 1}, (0, 8, 4, 0, 8, 6)),
            (19, {19: 2, 20: 2}, (8, 0, 4, 8, 0, 6)),
        ):
            sub = {edge for edge in e if extra[p] not in edge}
            require(active_set(initial, sub) == active_set(initial, e), "lock removal changed activity")
            restored = base | loans | dict(zip(a, paths, strict=True))
            require(all(restored[i] != restored[j] for i, j in sub), "lock removal did not restore a common shore")
        print("Opposite shore projections {-} and {+}; no swap glues with loans 20→2,10→1")
    else:
        require(feasible == [set(), set()] and not joint_low, "unexpected frozen low-only repair")
        comps = components(f, e, list(initial), (1, 2))
        batch = {frozenset(cc) for cc in comps if cc.intersection(extra.values())}
        require(batch == {frozenset({64, 65}), frozenset({66, 67})}, "wrong actual blocker component partition")
        flipped = set.union(*(set(cc) for cc in batch))
        row = base | {v: 3-initial[v] for v in flipped} | {20: 2, 19: 2}
        full = row | dict(zip(a, (8, 0, 4, 8, 0, 6), strict=True))
        require(all(full[i] != full[j] for i, j in e), "common low-only flipped row clashes")
        print(f"Frozen low-only impossible; pair (1,2) flips {tuple(sorted(flipped))}, 19→2,20→2")


def main() -> None:
    require(argv[1:] in ([], ["--mutate"], ["--guard"], ["--opposed"], ["--blocked"]), "unknown arguments")
    b, _, _, private = fixture(mutate=False)
    p = b[:28]
    guard = ray(p[9], 4, Q(1, 10**9))
    source = [b[28], b[30], traps(b)[0], *(b[private[i, h]] for i in (0, 2) for h in range(1, 8))]
    block = [contraction(z) for z in source]
    fresh = block + list(map(move, block))
    require(fresh[0][8].hi < 0 < fresh[1][8].lo and fresh[17][8].hi < 0 < fresh[18][8].lo,
            "unexpected repeat shores")
    hues = (0, 0, 4, *range(1, 8), *range(1, 8))
    require(set(map(move, p)) == set(p) and all(move(p[a]) == p[d] for a, d in zip(*PORTS, strict=True)),
            "wrong retained symmetry")
    mate = move(guard) if "--guard" not in argv else ray(p[10], 7, Q(1, 10**9))
    extra_pts = [(9, contraction(b[29])), (20, contraction(b[31])),
                 (10, move(contraction(b[29]))), (19, move(contraction(b[31])))]
    extra_seeds = (extra_pts if "--blocked" in argv else [extra_pts[0], extra_pts[3]] if "--opposed" in argv else [])
    extra = {v: i for i, (v, _) in enumerate(extra_seeds, 64)}
    extra_hues = tuple(1 if v in (9, 10) else 2 for v in extra)
    _, initial, e = placement(p, [guard, mate], fresh + [z for _, z in extra_seeds],
                              hues + tuple(PI[i] for i in hues) + extra_hues)
    if "--mutate" in argv:  # induced input with frozen point 33 omitted
        e = {edge for edge in e if 33 not in edge}
    active = active_set(initial, e)
    a = (*BLOCKS[0], *BLOCKS[1])
    layers = {v for ports in PORTS for v in ports}
    want = {13, 23, 28, 29, *a, *layers}
    require(active == want, "incorrect actual active set")
    f = set(range(len(initial))) - active
    if "--mutate" in argv:
        f.remove(33)
    adj = {v: neighbours(e, v) for v in range(len(initial))}
    require(not any(v in adj[w] for v in (28, *FIRST) for w in (29, *SECOND)), "packets linked")
    require(all(adj[v] <= adj[p] for v, p in ((28, 9), (29, 10))), "ray fails transfer")
    require({(i, j) for i, j in e if i in a and j in a} == {
        (x, y) for u, v, w in BLOCKS for x, y in ((u, v), (v, w))
    }, "wrong two mixed paths")
    require(all(0 == initial[u] == initial[v] != initial[w] for u, v, w in BLOCKS), "wrong mixed hues")
    blockers: dict[Pair, int] = {}
    for (u, v, w), (g, h) in zip(BLOCKS, PORTS, strict=True):
        for q, port in ((u, g), (v, h)):
            require(adj[q] & set(range(28)) == {port}, "wrong borrower port")
            private_v = (adj[q] & f).difference(extra.values())
            require({initial[z] for z in private_v} == set(range(1, 8))
                    and len(private_v) == 7 and all(adj[z] == {q} for z in private_v), "wrong actual private deletion")
            blockers.update({(q, initial[z]): z for z in private_v})
        for q in (u, v, w):
            require(not any(adj[q] <= adj[r] for r in range(28)), "a path vertex may transfer to B")
        require(initial[g] == initial[h] == 0, "old pressure layers do not start at zero")
    require(len(set(blockers.values())) == 28 and not set(a) & f, "not disjoint private pressures")
    for j in layers:
        deleted = {initial[v] for v in (adj[j] & f)}
        low = support(b[j]).intersection(range(4))
        require(low - deleted == ({0} if j in extra else low), "wrong actual low layer list")
        if j in extra:
            require({j} == adj[extra[j]].intersection(range(28)), "wrong alternate-blocker port")

    base = dict(enumerate(initial))
    base.update({13: 8, 28: base[9], 29: base[10]})
    frozen_only = {v: initial[v] for v in f}
    for u, v, _ in BLOCKS:
        require(lists_for(base, e, a)[a.index(u):a.index(v)+1] == ({8}, {8}), "wrong fixed-layer lists")
    for h in (19, 20):
        require(6 not in {initial[v] for v in adj[h] & f}, "neutral loan unavailable")
    zero_swap = base | {19: 6, 20: 6}
    for u, v, w in BLOCKS:
        zero_swap.update({u: 8, v: 0, w: initial[w]})
    require(all(zero_swap[i] != zero_swap[j] for i, j in e), "double neutral loan clashes")
    require(all(zero_swap[v] == c for v, c in frozen_only.items()), "no-swap changed exterior")

    # Both fixed-layer reserve edges have separate singleton deletion components.
    # A pair involving a foreign hue permits a simultaneous release on both paths.
    for pair in PAIRS:
        if pair in ((), (0, 8)):
            require(not (set(pair) & {initial[v] for v in blockers.values()}), "fixed-layer release possible")
            continue
        opts = components(f, e, list(initial), pair)
        for x, y, colour in product(BLOCKS[0][:2], BLOCKS[1][:2], set(pair) - {0, 8}):
            other = next(c for c in pair if c != colour)
            targets = [blockers[x, colour], blockers[y, colour]]
            require(all({z} in opts for z in targets), "private deletion flip is pinned or shared")
            row = base | dict.fromkeys(targets, other)
            for u, v, w in BLOCKS:
                row.update({u: colour if u in (x, y) else 8, v: colour if v in (x, y) else 8, w: initial[w]})
            if all(row[i] != row[j] for i, j in e):
                break
        else:
            raise ValueError("two-flip shared row missing")

    # Dropping an irreplaceable private deletion restores a one-loan repair.
    minimal = 0
    for (target, colour), z in blockers.items():
        subset = {edge for edge in e if z not in edge}
        require(active_set(initial, subset) == active, "deletion changed activity")
        remaining = next(h for block, (_, h) in zip(BLOCKS, PORTS, strict=True) if target not in block)
        free = colour not in {initial[v] for v in (adj[target] & f) - {z}}
        require((choose(base | {remaining: 6}, subset, a) is not None) == free,
                "wrong private deletion minimality")
        minimal += int(free)

    print(f"{len(initial)} sites, {len(e)} far edges; paths {BLOCKS}, ports {PORTS}")
    print("No swap: (8,0,own) per path with loans 19→6,20→6")
    print("All pairs/options extend; all layers fixed: 35 two-flip options, 2 impossible")
    print(f"At least two total layer changes + component flips; {minimal}/28 critical private blockers")
    if extra:
        test_low_loans(initial, e, f, base, extra)


if __name__ == "__main__":
    main()
