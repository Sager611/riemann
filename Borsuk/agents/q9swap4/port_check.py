"""Exact two-port obstruction to the two canonical rows, not to common-pair feasibility."""

from fractions import Fraction as Q
from itertools import product
from sys import argv

from chain_check import Box, I, Pair, add, fixture, rational, require, scale
from hull_choice_check import COLOURS, PAIRS
from neutral_trap_geometry import traps
from path_check import placement, ray

LAYERS = (9, 20)


def contraction(p: Box) -> Box:
    """Keep each inherited unit contact far while making compatibility strict."""
    t = Q(1, 10**9)
    return add(scale(p, I.p(1-t)), scale(rational((Q(1, 8),)*8+(Q(0),)), I.p(t)))


def guarded_rows(wing: int, initial: tuple[int, ...], a: set[int], *, mixed: bool) -> dict[int, int]:
    """One canonical prototype row, copied to the optional active ray."""
    row = dict(enumerate(initial))
    for g in ((8, 13) if wing < 0 else (18, 23)):
        if g in a:
            row[g] = 8
    if mixed:
        require(28 in a, "mixed leaf did not activate its ray")
        row[28] = row[9]
    return row


def lists_for(row: dict[int, int], edges: set[Pair], added: tuple[int, ...]) -> tuple[set[int], ...]:
    """Actual lists after substituting the exterior and old active labels."""
    return tuple(set(COLOURS)-{row[j if i == v else i] for i, j in edges if v in (i, j) and (
        j if i == v else i
    ) not in added} for v in added)


def choose(row: dict[int, int], edges: set[Pair], added: tuple[int, ...]) -> tuple[int, ...] | None:
    """Any proper full row from the actual available colours, or exhaust it."""
    for move in product(*lists_for(row, edges, added)):
        candidate = row | dict(zip(added, move, strict=True))
        if all(candidate[i] != candidate[j] for i, j in edges):
            return move
    return None


def replay(*, mixed: bool, mutate: bool) -> None:
    """Recompute activity, all deletions, every fixed-row pair and minimality."""
    core, nearest, _, blocker_map = fixture(mutate=False)
    selected = [28, 30] + [blocker_map[i, j] for i in (0, 2) for j in range(1, 8)]
    if mutate:
        selected.remove(blocker_map[0, 3])
    rays = [ray(core[9], 4, Q(1, 10**9))] if mixed else []
    fresh = [contraction(core[i]) for i in selected]
    hues = tuple(nearest[i] for i in selected)
    if mixed:
        fresh.append(contraction(traps(core)[0]))
        hues += (4,)
    nold, initial, edges = placement(core[:28], rays, fresh, hues)
    bor = (nold, nold+1)
    added = bor + ((len(initial)-1,) if mixed else ())
    require({e for e in edges if set(e) <= set(added)} == (
        {(bor[0], bor[1]), (bor[1], added[2])} if mixed else {(bor[0], bor[1])}
    ), "not the declared active path")
    blockers = {i: (bor[0] if k < 7 else bor[1], hues[k+2]) for k, i in enumerate(range(nold+2, nold+16))} if not mutate else {}
    if not mixed and not mutate:
        for u, (v, _) in blockers.items():
            require({i if j == u else j for i, j in edges if u in (i, j)} == {v}, "not a private singleton")
    a = {v for i, j in edges if initial[i] == initial[j] for v in (i, j)}
    require({*added, *LAYERS} <= a and not a & set(range(nold+2, nold+len(selected))), "incorrect actual flags")
    deleted = tuple({initial[j if i == t else i] for i, j in edges if t in (i, j) and (
        j if i == t else i
    ) not in a} for t in bor)
    require(all(d == set(range(1, 8)) for d in deleted), "missing actual foreign deletion")
    print(f"{len(initial)} points, {len(edges)} far edges, active new {tuple(initial[i] for i in added)}, pair lists {deleted}")
    repair = guarded_rows(-1, initial, a, mixed=mixed)
    repair[20] = 6
    if mixed:
        repair[28] = repair[9]
    require(choose(repair, edges, added) is not None, "unrestricted wing/loan repair missing")
    for wing in (-1, 1):
        row = guarded_rows(wing, initial, a, mixed=mixed)
        require(lists_for(row, edges, added)[:2] == ({8}, {8}), "two-port lists not both reserve")
        require(choose(row, edges, added) is None, "canonical row unexpectedly extends")
        if mixed:
            continue
        for p in PAIRS:
            if p in ((), (0, 8)):
                # Every frozen deletion at both borrowers is off-pair; the old layers are fixed.
                require(all(j not in p for _, j in blockers.values()), "pair can free a foreign label")
                continue
            hue = next(j for j in p if j not in (0, 8))
            blocker = next(v for v, port in blockers.items() if port == (bor[0], hue))
            move = p[1] if hue == p[0] else p[0]
            require(choose(row | {blocker: move}, edges, added) is not None, "singleton swap fails")
        for drop in range(nold, len(initial)):
            sub = {e for e in edges if drop not in e}
            new_a = {v for i, j in sub if initial[i] == initial[j] for v in (i, j)}
            subrow = guarded_rows(wing, initial, new_a, mixed=False)
            require(choose(subrow, sub, tuple(v for v in added if v != drop)) is not None,
                    "two-borrower obstruction not addition-minimal")
    print("Both canonical no-swap rows fail; a neutral layer loan repairs with no swaps.")
    if not mixed:
        print("Addition-minimal for no swaps; fixed layers (0,0): all options except empty and {0,8} repair.")


def main() -> None:
    """Replay both scope tests; dropping a private blocker invalidates the claim."""
    require(argv[1:] in ([], ["--mixed"], ["--mutate"]), "unknown arguments")
    replay(mixed="--mixed" in argv, mutate="--mutate" in argv)


if __name__ == "__main__":
    main()
