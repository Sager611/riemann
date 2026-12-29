"""Orbit counts on a closed six-deficit grid. No floating acceptance decisions."""

from fractions import Fraction as Q
from itertools import combinations, permutations

EDGES = list(combinations(range(4), 2))


def cycles(p: tuple[int, ...]) -> list[int]:
    remaining = set(range(6))
    result = []
    while remaining:
        i = min(remaining)
        size = 0
        while i in remaining:
            remaining.remove(i)
            size += 1
            j, k = EDGES[i]
            i = EDGES.index(tuple(sorted((p[j], p[k]))))
        result.append(size)
    return result


def count(low: int, high: int) -> int:
    if high < low:
        return 0
    total = 0
    for p in permutations(range(4)):
        ways = [1] + [0] * high
        for c in cycles(p):
            for i in range(c, high + 1):
                ways[i] += ways[i - c]
        total += sum(ways[max(0, low) :])
    assert total % 24 == 0
    return total // 24


def band(r: Q) -> tuple[Q, Q]:
    a = 16 * (Q(3, 8) - r)
    return a, a / (1 - a / 2)


def grid(r: Q, q: Q, w: Q) -> tuple[int, int]:
    # Grid intersects when high radius at lower corner >= r and
    # low radius at upper corner <= q.
    a, b = band(r)
    u, v = band(q)
    return count(-(-v // w) - 6, a // w), count(-(-u // w) - 6, b // w)


if __name__ == "__main__":
    for raw in [".040", ".030", ".020", ".015", ".010", ".005", ".000597"]:
        low, high = grid(Q(".357"), Q(".363"), Q(raw))
        print(raw, low, high, round(4320000 / high, 2), round(4320000 / low, 2))
