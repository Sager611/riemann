"""Cut families in outward, omitted-mask notation."""

# ruff: noqa: INP001
from itertools import combinations, product
from typing import Final

Cap = tuple[str, int]
Cut = tuple[Cap, ...]
FULL: Final = 127
TRIPLE: Final = 3
MIN_RADIAL: Final = 2
LABELS: Final = (1, 2, 4, 8, 16, 32, 64)
TARGET_CUT: Final[Cut] = (("z", 122), ("z", 124), ("w", 89))
ROOT_CUTS: Final[tuple[Cut, ...]] = tuple(
    (TARGET_CUT[0], TARGET_CUT[1], ("w", 121 ^ j)) for j in (8, 16, 32, 64)
)


def triangle(mask: int) -> Cut:
    """Triple of caps whose allowed pairs are the three triangle edges."""
    bits = [i for i in LABELS if i & mask]
    if mask & ~FULL or len(bits) != TRIPLE:
        msg = "triangle needs exactly three label bits"
        raise ValueError(msg)
    return tuple(("z", FULL ^ (i | j)) for i, j in combinations(bits, 2))


TRIANGLES: Final = tuple(mask for mask in range(FULL)
                         if mask.bit_count() == TRIPLE)


def private_triples(mask: int) -> tuple[Cut, ...]:
    """Every typed triple with one private label per row and private set mask."""
    anchor: tuple[int, ...] = tuple(i for i in LABELS if i & mask)
    outside = tuple(i for i in LABELS if not i & mask)
    if mask & ~FULL or len(anchor) != TRIPLE:
        msg = "private set needs exactly three label bits"
        raise ValueError(msg)
    result: list[Cut] = []
    for cols in product((3, 5, 6, 7), repeat=len(outside)):
        rows = tuple(
            a | sum(b for b, col in zip(outside, cols, strict=True) if col & (1 << i))
            for i, a in enumerate(anchor)
        )
        types = [("z", "w") if m.bit_count() >= MIN_RADIAL else ("z",) for m in rows]
        result.extend(tuple(zip(t, rows, strict=True)) for t in product(*types))
    return tuple(result)
