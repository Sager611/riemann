"""Exact abstract competing reserves before and after the 90-degree exclusion."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from itertools import permutations, product
from sys import stdout

from chords import require

type Edge = tuple[int, int]
AB = frozenset(product(range(3), range(3, 6)))
NEAR = (
    frozenset((i, 3 + (i - 1) % 3) for i in range(3))
    | frozenset((a, a + 6) for a in range(3))
    | frozenset((b, b + 3) for b in range(3, 6))
)
# With A phase -theta, B +theta, C 0, 30° < theta < 45°, these are
# the other matches of angle ≤90°, independent of the precise theta.
MID = (
    frozenset((i, i + 3) for i in range(3))
    | frozenset((i, 6 + (i - 1) % 3) for i in range(3))
    | frozenset((3 + i, 6 + (i + 1) % 3) for i in range(3))
)


def _extends(far: frozenset[Edge], *, omitted: frozenset[int]) -> bool:
    groups = tuple(
        tuple(v for v in span if v not in omitted)
        for span in (range(3), range(3, 6), range(6, 9))
    )
    options = tuple(permutations((i, 3, 4), len(g)) for i, g in enumerate(groups))
    vs = tuple(v for group in groups for v in group)
    for parts in product(*options):
        cols = dict(zip(vs, (c for part in parts for c in part), strict=True))
        if all(cols[x] != cols[y] for x, y in far if x in cols and y in cols):
            return True
    return False


def _moderate_star(far: frozenset[Edge]) -> bool:
    pairs = far & (NEAR | MID)
    return any(
        len({(y if x == v else x) // 3 for x, y in pairs if v in (x, y)}) > 1
        for v in range(9)
    )


def _core(seed: frozenset[Edge], absent: int, *, moderated: bool) -> None:
    omitted = frozenset({absent})
    require(not _extends(seed, omitted=omitted), "seed must fail")
    core = seed
    for e in sorted(seed):
        if not _extends(core - {e}, omitted=omitted):
            core -= {e}
    require(all(_extends(core - {e}, omitted=omitted) for e in core), "edge minimality")
    require(
        all(_extends(core, omitted=omitted | {v}) for v in range(9) if v != absent),
        "vertex minimality",
    )
    require(
        all(
            not {(a, b), (a, c), (b, c)} <= core
            for a, b, c in product(range(3), range(3, 6), range(6, 9))
        ),
        "triangle-free",
    )
    require(len(core & NEAR) == int(moderated), "number of near conflicts")
    require(_moderate_star(core) != moderated, "90-degree constraint")
    stdout.write(f"Omit {absent}: {len(core)} edges, minimal {sorted(core)}\n")


if __name__ == "__main__":
    require(Q(299, 349) ** 2 + Q(180, 349) ** 2 == 1, "unit phase")
    require(Q(1, 2) < Q(299, 349) ** 2 < Q(3, 4), "30 < theta < 45")
    two_stars = {(0, 3), (0, 4), (1, 4), (1, 6), (0, 8), (1, 8), (3, 7), (5, 6), (5, 7)}
    _core(frozenset(two_stars), 2, moderated=False)
    _core(
        (AB - {(0, 3), (0, 5), (1, 3)}) | {(0, 7), (0, 8), (3, 7), (3, 8)},
        6,
        moderated=True,
    )
