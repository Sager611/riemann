"""Exact certificate for P3 augmented by either pole band, using R2's pool."""

# ruff: noqa: INP001, T201

from fractions import Fraction as Q
from functools import cmp_to_key
from pathlib import Path
from sys import argv, path
from typing import TypeAlias

from gate_hull import require

path.insert(0, str(Path(__file__).resolve().parent.parent / "q9swap"))
from pool_batch import Alg, Coord, load, sign
from pool_verify import exact_pair, integer_points

BASE = range(8)
POOL_COUNT = 4050
T2 = Q(9999999, 10000000)
R = Q(1, 10**8)
DLO, DHI = Q(1, 1000), Q(2, 1000)
TOP, BOTTOM = Q(3, 4) - DLO, Q(3, 4) - DHI
ZERO: Alg = (Q(0),) * 4
Edge: TypeAlias = tuple[int, int]


def q(a: Q) -> Alg:
    """Embed a rational."""
    return (a, Q(0), Q(0), Q(0))


def add(x: Alg, y: Alg, scale: Q = Q(1)) -> Alg:
    """x+scale*y."""
    a, b, c, d = (u + scale * v for u, v in zip(x, y, strict=True))
    return a, b, c, d


def mul(x: Alg, scalar: Q) -> Alg:
    """Rational scalar product."""
    a, b, c, d = (scalar * z for z in x)
    return a, b, c, d


def compare(x: Alg, y: Alg) -> int:
    """Exact field ordering."""
    return sign(add(x, y, -Q(1)))


def axis(h: Q) -> Coord:
    """Construct the axial site at height h."""
    return (q(Q(1, len(BASE))),) * len(BASE), q(h)


def exact_data() -> tuple[list[Coord], list[int], set[Edge]]:
    """Read the reviewed pool with the two poles removed exactly as in R2."""
    raw, palettes, units, _ = load("pool3.json")
    poles = {axis(Q(3, 4)), axis(-Q(3, 4))}
    kept = [i for i, p in enumerate(raw) if p not in poles]
    idx = {v: i for i, v in enumerate(kept)}
    require(
        len(kept) == POOL_COUNT and kept[: len(BASE)] == list(BASE),
        "unexpected pool",
    )
    points = [raw[i] for i in kept]
    for i in BASE:
        require(points[i] == (tuple(q(Q(i == j)) for j in BASE), ZERO), "bad anchor")
    return (
        points,
        [palettes[i][0] for i in kept],
        {(idx[i], idx[j]) for i, j in units if i in idx and j in idx},
    )


def averages(mu: tuple[Alg, ...], j: int) -> tuple[Alg, Alg]:
    """Minimum and maximum subset average over subsets containing j."""
    other = sorted((mu[k] for k in BASE if k != j), key=cmp_to_key(compare))
    result = []
    for order, extremum in ((other, min), (other[::-1], max)):
        total = mu[j]
        possibilities = [total]
        for k, a in enumerate(order, start=2):
            total = add(total, a)
            possibilities.append(mul(total, Q(1, k)))
        result.append(extremum(possibilities, key=cmp_to_key(compare)))
    lo, hi = result
    return lo, hi


def compatible(dp: Alg, height: Alg, high: Alg) -> bool:
    """Check for potential compatibility using the lower bound."""
    slope = add(mul(height, Q(2)), high, -Q(12))
    lower = add(dp, slope, DLO if sign(slope) >= 0 else DHI)
    return sign(add(lower, q(-5 * R - 1))) <= 0


def possible(dp: Alg, height: Alg, low: Alg, high: Alg) -> bool:
    """Cover every compatible far edge with the band point's given max label."""
    slope = add(mul(height, Q(2)), low if sign(low) < 0 else ZERO, -Q(12))
    upper = add(dp, slope, DHI if sign(slope) >= 0 else DLO)
    return sign(add(upper, q(5 * R - T2))) > 0 and compatible(dp, height, high)


def scale_distance(x: tuple[int, int, int, int], den: int) -> Alg:
    """Convert exact squared-distance numerators to field coordinates."""
    a, b, c, d = x
    return Q(a, den), Q(b, den), Q(c, den), Q(d, den)


def screen(
    points: list[Coord],
    old: list[int],
    orientation: int,
) -> tuple[set[int], set[int], set[int]]:
    """Check axial isolation; obtain admitted, danger, and strict pole cell sets."""
    scaled, den = integer_points(
        [*points, *(axis(orientation * h) for h in (Q(3, 4), BOTTOM, TOP))],
    )
    pole, bottom, top = scaled[-3:]
    admitted, danger, strict = set[int](), set[int](), set[int]()
    for i, ((mu, h), z) in enumerate(zip(points, scaled[:-3], strict=True)):
        height = mul(h, Q(orientation))
        require(sign(add(height, q(-BOTTOM))) <= 0, "axial monotonicity fails")
        low_axis = scale_distance(exact_pair(z, bottom), den)
        high_axis = scale_distance(exact_pair(z, top), den)
        require(
            sign(add(high_axis, q(9 * R - T2))) <= 0
            or sign(add(low_axis, q(-9 * R - 1))) > 0,
            "new compatible far edge on axial tube",
        )
        dp = scale_distance(exact_pair(z, pole), den)
        if not compatible(dp, height, mu[old[i]]):
            continue
        admitted.add(i)
        if sign(height) < 0 and possible(dp, height, *averages(mu, old[i])):
            danger.add(i)
        if compare(mul(height, Q(3, 2)), mu[old[i]]) > 0:
            strict.add(i)
    return admitted, danger, strict


def main() -> None:
    """Verify reserve independence, own colour safety and cap attachment."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    points, old, edges = exact_data()
    for orientation in (-1, 1):
        keep, danger, strict = screen(points, old, orientation)
        reserve = danger | strict
        if argv[1:] and orientation < 0:
            reserve.remove(min(danger - strict))
        require(set(BASE) <= keep and not reserve & set(BASE), "bad anchors")
        require(danger <= reserve, "uncovered same-label cap edge")
        for i, j in edges:
            if i in keep and j in keep:
                require(not (i in reserve and j in reserve), "unit reserve conflict")
                if old[i] == old[j]:
                    require(i in reserve or j in reserve, "uncovered mono edge")
        print(
            f"Wing {orientation:+}: {len(keep)} admitted, {len(danger)} danger, "
            f"{len(strict)} strict pole cell, {len(reserve)} marked; "
            "axial tube isolated",
        )


if __name__ == "__main__":
    main()
