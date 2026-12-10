"""Integer Hall obstruction for regular order-chamber colourings of S⁵."""

# ruff: noqa: INP001
import sys
from itertools import accumulate, combinations
from typing import Final

from cut_family import ALL, N

Order = tuple[int, ...]
MaskPair = tuple[int, int]
ROWS: Final = (2, 3, 4, 5)
COLS: Final = (0, 1, 5, 6)
CROSS: Final[tuple[tuple[MaskPair, ...], ...]] = (
    ((124, 3), (125, 2), (60, 75), (124, 11)),
    ((8, 119), (121, 6), (56, 79), (120, 15)),
    ((112, 7), (113, 6), (48, 79), (112, 15)),
    ((96, 23), (97, 22), (32, 95), (96, 31)),
)


def prefixes(order: Order) -> set[int]:
    """Positive top blocks of a strict descending ordering."""
    return set(accumulate(1 << i for i in order[:-1]))


def rotations(order: Order) -> list[set[int]]:
    """Verify all clique adjacencies and return each rotation's top blocks."""
    if len(order) != N or set(order) != set(range(N)):
        sys.exit("invalid order")
    blocks = [prefixes(order[i:] + order[:i]) for i in range(N)]
    for a, b in combinations(blocks, 2):
        if not any((ALL ^ k) in b for k in a):
            sys.exit("missing antipodal edge")
    return blocks


def check() -> None:
    """Check strict prefix chords at 23/25 and the Hall deficiency."""
    a = rotations(tuple(range(N)))
    b = rotations((0, 1, 2, 4, 5, 6, 3))
    if len(set(ROWS)) + len(set(COLS)) <= N:
        sys.exit("not Hall deficient")
    for i, entries in zip(ROWS, CROSS, strict=True):
        for j, (p, q) in zip(COLS, entries, strict=True):
            if p not in a[i] or q not in b[j]:
                sys.exit(f"bad prefixes at {i}, {j}")
            x, y = p.bit_count(), q.bit_count()
            d = N * (p & q).bit_count() - x*y
            if d >= 0 or 15*d*d < 8*x*(N-x)*y*(N-y):
                sys.exit(f"weak chord at {i}, {j}")
    # 433/625 + 1/50 = 1782/2500.
    if 8*2500**2 <= 15*1782**2:
        sys.exit("the bottleneck would not clear the target after perturbation")
    sys.stdout.write("two 7-cliques; 16 cross conflicts; Hall 4 > 3; all exact\n")


if __name__ == "__main__":
    check()
