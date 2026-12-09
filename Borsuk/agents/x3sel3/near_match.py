"""Exact three-hard abstract matching after the one-contact-gap lemma."""

# ruff: noqa: INP001
from collections.abc import Iterator
from itertools import combinations, product
from sys import stdout

from chords import require


type Edge = tuple[int, int]
type Triple = tuple[int, int, int]
GROUPS = ((0, 1, 2), (3, 4, 5), (6, 7, 8))
AB = frozenset(product(*GROUPS[:2]))
AC = frozenset(product(GROUPS[0], GROUPS[2]))
BC = frozenset(product(*GROUPS[1:]))
AC_NEAR = frozenset(zip(*GROUPS[::2], strict=True))
BC_NEAR = frozenset(zip(*GROUPS[1:], strict=True))
AB_NEAR = frozenset((i, 3 + (i - 1) % 3) for i in GROUPS[0])


def _powerset(edges: frozenset[Edge]) -> Iterator[frozenset[Edge]]:
    rows = sorted(edges)
    for k in range(len(rows) + 1):
        yield from map(frozenset, combinations(rows, k))


def _extends(far: frozenset[Edge], *, deleted: int = -1) -> bool:
    # Rays of different slots in one owner differ by exactly 120°.
    groups = tuple(tuple(v for v in group if v != deleted) for group in GROUPS)
    if deleted != -1:
        # Local permutations: after a deletion a two-ray owner can use contact
        # and one reserve; a full triple must use both.
        from itertools import permutations  # noqa: PLC0415

        vs = tuple(v for group in groups for v in group)
        choices = tuple(permutations((i, 3, 4), len(g)) for i, g in enumerate(groups))
        for parts in product(*choices):
            cols = dict(zip(vs, (c for part in parts for c in part), strict=True))
            if all(deleted in e or cols[e[0]] != cols[e[1]] for e in far):
                return True
        return False
    independent: list[Triple] = []
    for a, b, c in product(*GROUPS):
        if (a, b) not in far and (a, c) not in far and (b, c) not in far:
            if any(a != i and b != j and c != k for i, j, k in independent):
                return True
            independent.append((a, b, c))
    return False


def _all_near_safe() -> None:
    rows = 0
    for ab, ac in product(_powerset(AB-AB_NEAR), _powerset(AC-AC_NEAR)):
        # Enlarging BC is worst. Exactly these edges are allowed by each
        # triangle on the fixed AB and AC plus the safe BC diagonal.
        bc = frozenset((b, c) for b, c in BC-BC_NEAR
                       if all((a, b) not in ab or (a, c) not in ac for a in GROUPS[0]))
        rows += 1
        require(_extends(ab | ac | bc), f"all-safe counterexample: {ab}, {ac}, {bc}")
    stdout.write(f"All-near-safe: {rows} maximal completions extend\n")


def _one_near_conflict() -> None:
    seed = (AB - {(0, 5), (1, 3)}) | {(5, 6), (0, 7), (0, 8)}
    require(not _extends(seed), "incoherent one-risky seed")
    core = seed
    for e in sorted(seed):
        tentative = core - {e}
        if not _extends(tentative):
            core = tentative
    require(all(_extends(core-{e}) for e in core), "edge minimality")
    require(all(_extends(core, deleted=v) for v in range(9)), "vertex minimality")
    require(len(core & AB_NEAR) == 1 and not core & (AC_NEAR | BC_NEAR), "one near edge")
    require(all(not {(a,b), (a,c), (b,c)} <= core for a,b,c in product(*GROUPS)), "no far triangle")
    stdout.write(f"One-near-conflict core ({len(core)} edges): {sorted(core)}\n")


if __name__ == "__main__":
    _all_near_safe()
    _one_near_conflict()
