"""Exact eightfold-grid pilot for common-pair and disjoint batches.

# /// script
# dependencies = ["python-sat"]
# ///
"""

from collections.abc import Iterable
from itertools import combinations
from random import Random
from sys import argv
from typing import NamedTuple, TypeAlias

from pysat.solvers import Cadical195  # type: ignore[import-untyped]

BASE = range(8)
RESERVE = 8
COLS = range(9)
COLOUR_PAIRS = tuple(combinations(BASE, 2))
Pair: TypeAlias = tuple[int, int]


class Point(NamedTuple):
    """Eight times each barycentric coordinate and the height."""

    mu: tuple[int, ...]
    height: int

    @property
    def label(self) -> int:
        """Least nearest anchor."""
        return self.mu.index(max(self.mu))


def require(condition: bool, message: str) -> None:
    """Fail independently of assertion settings."""
    if not condition:
        raise ValueError(message)


def d128(p: Point, q: Point) -> int:
    """128 times squared distance."""
    return (
        sum((a - b) ** 2 for a, b in zip(p.mu, q.mu, strict=True))
        + 2 * (p.height - q.height) ** 2
    )


def support(text: str) -> frozenset[int]:
    """Parse a support."""
    return frozenset(map(int, text))


def layer(ids: Iterable[int], wing: int) -> Point:
    """A site on a four-layer."""
    return Point(tuple(3 if j in ids else -1 for j in BASE), 2 * wing)


def low(ids: Iterable[int]) -> Point:
    """A lower two-site."""
    return Point(tuple(4 * int(j in ids) for j in BASE), -4)


ANCHORS = tuple(Point(tuple(8 * int(i == j) for j in BASE), 0) for i in BASE)
SEED = (
    *ANCHORS,
    layer(support("0246"), 1),
    layer(support("1357"), 1),
    low(support("03")),
    low(support("12")),
    low(support("45")),
    layer(support("0145"), -1),
)
CANDIDATES = tuple(
    p
    for p in (
        *(layer(ids, s) for ids in combinations(BASE, 4) for s in (-1, 1)),
        *(low(ids) for ids in COLOUR_PAIRS),
    )
    if p not in SEED and all(d128(p, q) <= 128 for q in SEED)
)


def graph(points: tuple[Point, ...]) -> tuple[list[Pair], set[int]]:
    """Verify exact geometry and classify the active patch."""
    require(points[:8] == ANCHORS, "wrong anchors")
    require(
        all(len(p.mu) == 8 and sum(p.mu) == 8 for p in points), "bad affine coordinates"
    )
    require(all(abs(p.height) <= 4 for p in points), "orientation ineligible")
    for direction in (-1, 1):
        require(
            any(direction * p.height < 2 and min(p.mu) < 0 for p in points),
            "not residual",
        )
    edges = []
    for (i, p), (j, q) in combinations(enumerate(points), 2):
        d = d128(p, q)
        require(0 < d <= 96 or d == 128, "incompatible or extra threshold")
        if d == 128:
            edges.append((i, j))
    active = {v for i, j in edges if points[i].label == points[j].label for v in (i, j)}
    return edges, active


def solve(
    points: tuple[Point, ...], pair: Pair | None, *, strict: bool = False
) -> list[int] | None:
    """Test the rules; a common pair constrains the exterior and optionally the patch."""
    edges, active = graph(points)

    def lit(v: int, c: int) -> int:
        return 9 * v + c + 1

    with Cadical195() as solver:
        for v, p in enumerate(points):
            own = p.label
            if v in BASE:
                pal = (own,)
            elif v in active:
                pal = (
                    (*pair, RESERVE)
                    if strict and pair is not None and own in pair
                    else ((own, RESERVE) if strict else tuple(COLS))
                )
            elif pair is not None:
                pal = pair if own in pair else (own,)
            else:
                pal = tuple(BASE)
            solver.add_clause([lit(v, c) for c in pal])
            for c, e in combinations(COLS, 2):
                solver.add_clause([-lit(v, c), -lit(v, e)])
        for i, j in edges:
            for c in COLS:
                solver.add_clause([-lit(i, c), -lit(j, c)])
            if i not in active and j not in active:
                a, b = points[i].label, points[j].label
                solver.add_clause([-lit(i, b), lit(j, a)])
                solver.add_clause([-lit(j, a), lit(i, b)])
        if not solver.solve():
            return None
        out = set(solver.get_model())
    return [next(c for c in COLS if lit(v, c) in out) for v in range(len(points))]


def sample(rng: Random, *, full: bool) -> tuple[Point, ...]:
    """Greedy compatible union keeping all six inherited non-anchor sites."""
    others = list(CANDIDATES)
    rng.shuffle(others)
    selected = list(SEED)
    for p in others:
        if all(d128(p, q) <= 128 for q in selected) and (full or rng.randrange(2)):
            selected.append(p)
    return tuple(selected)


def main() -> None:
    """Bounded test, stopping at the first all-pairs obstruction."""
    count = int(argv[1]) if len(argv) == 2 else 96
    require(count > 0, "empty run")
    rng = Random(9315)
    one_fixed = 0
    survivors = len(COLOUR_PAIRS)
    first_fixed = True
    print(f"{len(CANDIDATES)} exact candidates compatible with the seed")
    for k in range(count):
        p = sample(rng, full=k % 2 == 0)
        valid = [ab for ab in COLOUR_PAIRS if solve(p, ab, strict=True) is not None]
        survivors = min(survivors, len(valid))
        if (1, 5) not in valid:
            one_fixed += 1
            if first_fixed:
                print(
                    f"First (1,5) strict failure k={k}; {len(valid)} other pairs survive"
                )
                first_fixed = False
        if not valid:
            print(f"Candidate k={k}, {len(p)} points: {p[8:]}")
            print(
                f"Common exterior pair(s): {[ab for ab in COLOUR_PAIRS if solve(p, ab)]}"
            )
            print(f"Base-only disjoint batch exists: {solve(p, None) is not None}")
            break
    print(
        f"{k + 1} trials, minimum strict survivors={survivors}, (1,5) strict failures={one_fixed}"
    )


if __name__ == "__main__":
    main()
