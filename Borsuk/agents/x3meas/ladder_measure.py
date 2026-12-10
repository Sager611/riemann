"""Integrate successful orders over exact tick-cell rectangles of the ladders."""

# ruff: noqa: INP001
from fractions import Fraction
from itertools import pairwise, permutations, product
from sys import argv, stdout

from ordered_phase import Case, _ladder, _orders, _safe

Slot = tuple[int, int]
RANGES = tuple(permutations(range(3), 2))


def require(*, condition: bool) -> None:
    """Reject disagreement even under optimization."""
    if not condition:
        msg = "ladder volume check failed"
        raise ValueError(msg)


def forbidden(a: int, b: int, n: int) -> set[Slot]:
    """Cross-owner slot incidences with a odd and b+1 even cuts passed."""
    mask = set()
    for cell, present in (
        ((2, 0), a >= 1),
        ((2, 1), a >= b + 2),
        ((0, 0), a <= b),
        ((0, 1), a <= n and b < n),
        ((0, 2), a >= 1 and b >= 1),
        ((0, 0), a > b and b < n),
        ((1, 2), a < b),
        ((1, 0), a < n and b < n),
    ):
        if present:
            mask.add(cell)
    i = 1 if a >= 1 else 2
    mask.update(((i, 0), (2 if a > n else 0, 1 if b == n else 2)))
    if b >= 1:
        mask.add((i, 2))
    return mask


def orders(mask: set[Slot]) -> int:
    """Count ordered size-two matchings in the allowed slot matrix."""
    return sum(
        (i, j) not in mask and (k, ell) not in mask
        for (i, k), (j, ell) in product(RANGES, repeat=2)
    )


def _cuts(case: Case, owner: int) -> tuple[int, ...]:
    return tuple(
        sorted({0, case.width} | {t % case.width for o, t in case.rows if o == owner}),
    )


def _enumerate(n: int, *, mutate: bool) -> Fraction:
    case = _ladder(2 * n + 1)
    aa = tuple(pairwise(_cuts(case, 0)))
    bb = tuple(pairwise(_cuts(case, 1)))
    require(condition=len(aa) == n + 2 and len(bb) == n + 1)
    full_orders = _orders()
    mass = 0
    corner = [[0, 0], [0, 0]]
    for (a, (lo, hi)), (b, (le, he)) in product(enumerate(aa), enumerate(bb)):
        mask = forbidden(a, b, n)
        if mutate and a == 0 and b == 0:
            mask.remove((2, 0))
        slots = tuple(
            ((2 * t - (lo + hi if o == 0 else le + he)) % (6 * case.width))
            // (2 * case.width)
            for o, t in case.rows
        )
        direct_mask = {
            (slots[u], slots[v]) if case.rows[u][0] == 0 else (slots[v], slots[u])
            for u, v in case.edges
        }
        require(condition=mask == direct_mask)
        count = orders(mask)
        if n == 1:
            require(
                condition=count
                == sum(
                    _safe(case, order, (lo + hi, le + he, 0)) for order in full_orders
                ),
            )
        corner[a == n + 1][b == n] += (hi - lo) * (he - le) * count
        mass += (hi - lo) * (he - le) * count
    u, v = case.width - (2 * n + 1), case.width - 2 * n
    require(condition=corner == [[8 * n**2 + 16, (4 * n + 8) * v], [8 * u, 8 * u * v]])
    return Fraction(mass, 36 * case.width**2)


def main() -> None:
    """Replay exact integration with two independent slot computations."""
    for n in (1, 8, 32):
        volume = _enumerate(n, mutate="--mutate" in argv)
        stdout.write(f"m={2*n+1}: mu={volume} (~{float(volume):.12f})\n")
    delta = Fraction(1, 240000)
    limit = (4 - 7 * delta + 4 * delta**2) / 18
    stdout.write(f"limit: mu={limit} (~{float(limit):.12f})\n")


if __name__ == "__main__":
    main()
