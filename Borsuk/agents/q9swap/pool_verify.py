"""Independent exact verification of the fixed-pair P3 table and its margin."""

import json
from fractions import Fraction as Q
from math import isqrt, lcm
from pathlib import Path
from sys import argv
from typing import TypeAlias

import numpy as np
from numpy.typing import NDArray
from pool_batch import BASE, COLS, Alg, Coord, Edge, load, sign
from replay import require

Ints: TypeAlias = tuple[int, int, int, int]
Arr: TypeAlias = NDArray[np.int64]
GRID = 1 << 27
THRESHOLD = Q(999999, 1000000)
INCOMPATIBLE = Q(1000001, 1000000)
DEN2 = 2 * GRID**2


def root(n: int) -> tuple[Q, Q]:
    """Rational endpoints enclosing sqrt(n)."""
    scale = 1 << 64
    a = isqrt(n * scale**2)
    return Q(a, scale), Q(a + 1, scale)


def enclosing_grid(points: list[Coord]) -> tuple[Arr, Arr]:
    """Enclose every coordinate by integers over GRID."""
    roots = [(Q(1), Q(1)), *(root(n) for n in (6, 21, 126))]
    low: list[list[int]] = []
    high: list[list[int]] = []
    for mu, height in points:
        lo, hi = [], []
        for z in (*mu, height):
            terms = [(c * a, c * b) for c, (a, b) in zip(z, roots, strict=True)]
            s = GRID * sum(min(a, b) for a, b in terms)
            t = GRID * sum(max(a, b) for a, b in terms)
            lo.append(s // 1)
            hi.append(-(-t // 1))
        require(
            all(-GRID <= a <= b <= GRID for a, b in zip(lo, hi, strict=True)),
            "fixed-point overflow guard",
        )
        low.append(lo)
        high.append(hi)
    return np.array(low, dtype=np.int64), np.array(high, dtype=np.int64)


def integer_points(points: list[Coord]) -> tuple[list[tuple[Ints, ...]], int]:
    """Use a common denominator for the exact fallback."""
    den = lcm(*(q.denominator for mu, s in points for z in (*mu, s) for q in z))

    def scaled(z: Alg) -> Ints:
        a, b, c, d = z
        return int(den * a), int(den * b), int(den * c), int(den * d)

    return [tuple(scaled(z) for z in (*mu, s)) for mu, s in points], 2 * den**2


def exact_pair(x: tuple[Ints, ...], y: tuple[Ints, ...]) -> Ints:
    """Numerator of d² over twice the common squared denominator."""
    q0 = q1 = q2 = q3 = 0
    for j, (u, v) in enumerate(zip(x, y, strict=True)):
        a, b, c, d = (a - b for a, b in zip(u, v, strict=True))
        w = 2 if j == len(BASE) else 1
        q0 += w * (a * a + 6 * b * b + 21 * c * c + 126 * d * d)
        q1 += w * (2 * a * b + 42 * c * d)
        q2 += w * (2 * a * c + 12 * b * d)
        q3 += w * (2 * a * d + 2 * b * c)
    return q0, q1, q2, q3


def cmp(d: Ints, den: int, t: Q) -> int:
    """Exact comparison of the distance numerator with a rational threshold."""
    a, b, c, e = d
    return sign((Q(a) - den * t, Q(b), Q(c), Q(e)))


def exact_graph(points: list[Coord], all_units: set[Edge]) -> None:
    """Check all nonunit pairs separate from 1 even after small perturbation."""
    low, high = enclosing_grid(points)
    scaled, scale = integer_points(points)
    small = (DEN2 * THRESHOLD) // 1
    big = -(-(DEN2 * INCOMPATIBLE) // 1)
    seen: set[Edge] = set()
    tests = 0
    for i in range(len(points) - 1):
        a, b = low[i] - high[i + 1 :], high[i] - low[i + 1 :]
        aa, bb = a * a, b * b
        l2 = np.where((a > 0) | (b < 0), np.minimum(aa, bb), 0)
        h2 = np.maximum(aa, bb)
        lsum = l2.sum(axis=1) + l2[:, -1]
        hsum = h2.sum(axis=1) + h2[:, -1]
        if i in BASE:
            require(not bool(np.any(lsum >= big)), "point outside an anchor ball")
        for off in np.nonzero((hsum > small) & (lsum < big))[0]:
            j = i + 1 + int(off)
            d = exact_pair(scaled[i], scaled[j])
            tests += 1
            side = cmp(d, scale, Q(1))
            if side == 0:
                seen.add((i, j))
            elif side < 0:
                require(cmp(d, scale, THRESHOLD) <= 0, f"small gap at {(i, j)}")
            else:
                require(i not in BASE, "point outside an anchor ball")
                require(cmp(d, scale, INCOMPATIBLE) >= 0, f"far gap at {(i, j)}")
    require(seen == all_units, "stored unit graph disagrees with exact geometry")
    print(
        f"{len(points) * (len(points) - 1) // 2} pairs; {tests} exact field fallbacks"
    )


def main() -> None:
    """Check the table, closest labels, and all pair statuses."""
    require(argv[1:] in ([], ["--mutate"], ["--p2"]), "unknown arguments")
    p2 = argv[1:] == ["--p2"]
    raw, palettes, edges, _ = load("pool.json" if p2 else "pool3.json")
    points: list[Coord] = []
    old: list[int] = []
    index: dict[int, int] = {}
    for u, (mu, height) in enumerate(raw):
        require(
            len(mu) == len(BASE)
            and all(sum(m[k] for m in mu) == int(k == 0) for k in range(4)),
            "bad affine coordinates",
        )
        if abs(height[0]) == Q(3, 4) and not any(height[1:]):
            require(all(z == (Q(1, 8), Q(0), Q(0), Q(0)) for z in mu), "not a pole")
            continue
        h, b, c, d = height
        cap = Q(748, 1000)
        require(
            sign((h - cap, b, c, d)) <= 0 and sign((h + cap, b, c, d)) >= 0,
            "prototype too close to a pole",
        )
        index[u] = len(points)
        points.append((mu, height))
        old.append(palettes[u][0])
    for j in BASE:
        mu, height = points[j]
        require(
            not any(height)
            and all(z == (Q(k == j), Q(0), Q(0), Q(0)) for k, z in enumerate(mu)),
            "bad anchor",
        )
    units = {(index[i], index[j]) for i, j in edges if i in index and j in index}
    name = "pool_batch_col.json" if p2 else "pool3_single_col.json"
    table: list[int] = json.loads(
        Path(__file__).with_name(name).read_text(encoding="utf-8")
    )
    require(
        len(table) == len(points) and all(type(c) is int and c in COLS for c in table),
        "invalid table",
    )
    if argv[1:] == ["--mutate"]:
        i, j = min((i, j) for i, j in units if i not in BASE)
        table[i] = table[j]
    require(all(table[i] == i for i in BASE), "bad anchor colours")
    for i, j in units:
        require(table[i] != table[j], f"monochromatic edge {(i, j)}")
        if old[i] != old[j]:
            pair_ok = (table[i] == old[j]) == (table[j] == old[i])
            require(pair_ok, f"nonreciprocal transfer {(i, j)}")
    pairs = {
        tuple(sorted((a, b)))
        for a, b in zip(old, table, strict=True)
        if b in BASE and a != b
    }
    require(p2 or pairs == {(1, 5)}, "wrong common pair")
    exact_graph(points, units)
    print(f"{len(points)} points, {len(units)} unit edges.", end=" ")
    print(f"Base move pairs: {sorted(pairs)}")


if __name__ == "__main__":
    main()
