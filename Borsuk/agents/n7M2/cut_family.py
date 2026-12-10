"""Symmetry inventory of seven-label typed minimal cap cuts."""

# ruff: noqa: INP001
from collections import Counter
from collections.abc import Iterator
from functools import reduce
from itertools import combinations_with_replacement, permutations
from math import factorial, prod
from operator import and_
from typing import Final

N: Final = 7
LO: Final = 2
HI: Final = 5
FOUR: Final = 4
FIVE: Final = 5
ALL: Final = (1 << N) - 1
SCOPES: Final = ("core", "five", "mixed", "full")

# A profile stores the seven column incidences and the mask of radial rows.
Profile = tuple[tuple[int, ...], int]


def submasks(mask: int) -> Iterator[int]:
    """Enumerate all submasks, including zero."""
    sub = mask
    while sub:
        yield sub
        sub = (sub - 1) & mask
    yield 0


def profiles(k: int) -> Iterator[Profile]:
    """Assign one private column per row and distribute the residual columns."""
    bits = tuple(1 << i for i in range(k))
    for rest in combinations_with_replacement(range(1, 1 << k), N - k):
        cols = tuple(sorted(bits + rest))
        radial = sum(
            b for b in bits if LO <= sum(bool(a & b) for a in cols) <= HI
        )
        for types in submasks(radial):
            yield cols, types


def translate(mask: int, perm: tuple[int, ...]) -> int:
    """Apply a permutation of row bits."""
    return sum(b for i, b in enumerate(perm) if (1 << i) & mask)


def orbit_rows(k: int) -> Iterator[tuple[Profile, int]]:
    """One representative per S7 orbit, with its number of labelled cuts."""
    seen: set[Profile] = set()
    row_perms = tuple(permutations(1 << i for i in range(k)))
    for cols, types in profiles(k):
        if (cols, types) in seen:
            continue
        orbit = {
            (tuple(sorted(translate(a, p) for a in cols)), translate(types, p))
            for p in row_perms
        }
        seen.update(orbit)
        row_sym = len(row_perms) // len(orbit)
        columns_sym = prod(factorial(m) for m in Counter(cols).values())
        size, rem = divmod(factorial(N), row_sym * columns_sym)
        if rem:
            raise ValueError
        yield min(orbit), size


def private_bits(masks: list[int]) -> int:
    """Return exactly those labels appearing in one mask."""
    union = repeated = 0
    for m in masks:
        repeated |= union & m
        union |= m
    return union ^ repeated


def in_five_fold(k: int, private: int) -> bool:
    """Whether the size or private-column count allows a five-cut or its fold."""
    return k == FIVE or (k == FOUR and private >= FIVE)


def in_scope(masks: list[int], private: int, *, mixed: bool, scope: str) -> bool:
    """Test final-cut scope after coverage and minimality."""
    if scope == "full":
        return True
    family = in_five_fold(len(masks), private)
    if scope == "core":
        return family and bool(reduce(and_, masks))
    return family or (scope == "mixed" and mixed)


def mixed_five_parent(k: int, cols: tuple[int, ...], types: int) -> bool:
    """Test whether a five-cut is mixed or a four-cut can fold from a mixed one."""
    if k == FIVE:
        return 0 < types < (1 << k) - 1
    return k == FOUR and any(
        cols.count(b) >= LO and (types & ~b or sum(bool(a & b) for a in cols) > LO)
        for b in (1 << j for j in range(k))
    )


def inventory() -> None:
    """Print aggregate orbit and labelled-cut counts per size."""
    print("k all mixed fivefold mixed_parent (each: orbits,cuts)")  # noqa: T201
    for k in range(LO, N + 1):
        no = nc = mo = mc = fo = fc = po = pc = 0
        for (cols, types), size in orbit_rows(k):
            no += 1
            nc += size
            if 0 < types < (1 << k) - 1:
                mo += 1
                mc += size
            if in_five_fold(k, sum(a.bit_count() == 1 for a in cols)):
                fo += 1
                fc += size
            if mixed_five_parent(k, cols, types):
                po += 1
                pc += size
        ordered = sum(
            factorial(N) // prod(factorial(m) for m in Counter(cols).values())
            for cols, _ in profiles(k)
        )
        if ordered != nc * factorial(k):
            raise ValueError
        print(k, (no, nc), (mo, mc), (fo, fc), (po, pc))  # noqa: T201


if __name__ == "__main__":
    inventory()
