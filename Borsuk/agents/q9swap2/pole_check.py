"""Check axial and lateral pole insertions in the inherited covered P3 class."""

import json
from collections import Counter
from functools import cmp_to_key
from fractions import Fraction as Q
from pathlib import Path
from sys import argv, path
from typing import Literal, TypeAlias

from gate_hull import require

ORIGIN = Path(__file__).resolve().parent.parent / "q9swap"
path.insert(0, str(ORIGIN))
from pool_batch import Alg, Coord, clauses, lit, load, sign  # noqa: E402
from pool_verify import exact_pair, integer_points  # noqa: E402

BASE = range(8)
PAIR = {1, 5}
RESERVE = 8
T2 = Q(9999999, 10000000)
R = Q(1, 10**8)
MARGIN = 5 * R
DLO, DHI = Q(1, 1000), Q(2, 1000)
TOP, BOTTOM = Q(3, 4) - DLO, Q(3, 4) - DHI
ZERO: Alg = (Q(0),) * 4
Kind = Literal["both", "cap", "axis"]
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
    """The axial site at the specified height."""
    return (q(Q(1, 8)),) * 8, q(h)


def exact_data() -> tuple[list[Coord], list[int], set[Edge]]:
    """Read the already certified pool, with poles removed exactly as in R2."""
    raw, palettes, units, _ = load("pool3.json")
    poles = {axis(Q(3, 4)), axis(-Q(3, 4))}
    kept = [i for i, p in enumerate(raw) if p not in poles]
    idx = {v: i for i, v in enumerate(kept)}
    require(len(kept) == 4050, "unexpected prototype count")
    return [raw[i] for i in kept], [palettes[i][0] for i in kept], {
        (idx[i], idx[j]) for i, j in units if i in idx and j in idx
    }


def truncated_averages(mu: tuple[Alg, ...], j: int) -> tuple[Alg, Alg]:
    """Minimum and maximum average of a subset containing j."""
    other = sorted((mu[k] for k in BASE if k != j), key=cmp_to_key(compare))
    result = []
    for order, extremum in ((other, min), (other[::-1], max)):
        total = mu[j]
        averages = [total]
        for k, a in enumerate(order, start=2):
            total = add(total, a)
            averages.append(mul(total, Q(1, k)))
        result.append(extremum(averages, key=cmp_to_key(compare)))
    lo, hi = result
    return lo, hi


def compatible(dp: Alg, signed_height: Alg, high: Alg) -> bool:
    """Fail only if every pole-band point with this average bound is incompatible."""
    slope = add(mul(signed_height, Q(2)), high, -Q(12))
    lower = add(dp, slope, DLO if sign(slope) >= 0 else DHI)
    return sign(add(lower, q(-MARGIN - 1))) <= 0


def potential(dp: Alg, signed_height: Alg, low: Alg, high: Alg) -> bool:
    """Conservative compatible far-edge test for a pole-band point with a given max label."""
    min_avg = low if sign(low) < 0 else ZERO
    upper_slope = add(mul(signed_height, Q(2)), min_avg, -Q(12))
    upper = add(dp, upper_slope, DHI if sign(upper_slope) >= 0 else DLO)
    return sign(add(upper, q(MARGIN - T2))) > 0 and compatible(dp, signed_height, high)


def screen(points: list[Coord], *, kind: Kind) -> tuple[list[set[Edge]], list[set[int]], list[set[int]]]:
    """Cover all compatible d>T pairs touching a pole-band point."""
    tail = [axis(s * h) for s in (-1, 1) for h in (Q(3, 4), BOTTOM, TOP)]
    scaled, den = integer_points(points + tail)
    possible = [set[Edge](), set[Edge]()]
    axis_ambiguous = [set[int](), set[int]()]
    admitted = [set[int](), set[int]()]
    for i, ((mu, h), z) in enumerate(zip(points, scaled[: len(points)], strict=True)):
        mm, nn = min(mu, key=cmp_to_key(compare)), max(mu, key=cmp_to_key(compare))
        avg: list[tuple[Alg, Alg]] | None = None
        for wing, s in enumerate((-1, 1)):
            pole, lo, hi = scaled[len(points) + 3 * wing : len(points) + 3 * (wing + 1)]
            if kind != "cap":
                dlow = exact_pair(z, lo)
                dhigh = exact_pair(z, hi)
                require(sign(add(mul(h, Q(s)), q(-BOTTOM))) <= 0, "axial monotonicity fails")
                if sign(add(tuple_q(dhigh, den), q(9 * R - T2))) > 0 and sign(add(tuple_q(dlow, den), q(-9 * R - 1))) <= 0:
                    axis_ambiguous[wing].add(i)
            if kind != "axis":
                dp = tuple_q(exact_pair(z, pole), den)
                height = mul(h, Q(s))
                if compatible(dp, height, nn):
                    admitted[wing].add(i)
                if potential(dp, height, mm, nn):
                    if avg is None:
                        avg = [truncated_averages(mu, j) for j in BASE]
                    for j, (a, b) in enumerate(avg):
                        if potential(dp, height, a, b):
                            possible[wing].add((i, j))
    return possible, axis_ambiguous, admitted


def tuple_q(x: tuple[int, int, int, int], den: int) -> Alg:
    """Convert a distance's common denominator to rational field coordinates."""
    a, b, c, d = x
    return Q(a, den), Q(b, den), Q(c, den), Q(d, den)


def forbidden(points: list[Coord], old: list[int], possible: set[Edge], s: int) -> set[Edge]:
    """Table must not meet the fixed initial pole colour on a potential edge."""
    return {(i, j) for i, j in possible if old[i] != j or sign(mul(points[i][1], Q(s))) < 0}


def synthesize(old: list[int], edges: set[Edge], keep: set[int], forbid: set[Edge]) -> list[int] | None:
    """Propose an exact fixed-pair table; verification does not use this solver."""
    from pysat.solvers import Cadical195  # type: ignore[import-untyped]  # noqa: PLC0415

    selected = sorted(keep)
    ids = {v: i for i, v in enumerate(selected)}
    labels = [old[i] for i in selected]
    pairs = [(ids[i], ids[j]) for i, j in sorted(edges) if i in keep and j in keep]
    n = len(labels)
    chosen = [9 * n + i + 1 for i in range(n)]
    ex = [10 * n + i + 1 for i in range(n)]
    with Cadical195() as solver:
        solver.append_formula(clauses(labels, pairs, chosen, ex))
        for v, a in enumerate(labels):
            for c in BASE:
                if a != c and {a, c} != PAIR:
                    solver.add_clause([-lit(v, c)])
        for v, c in sorted(forbid):
            if v in keep:
                solver.add_clause([-lit(ids[v], c)])
        if not solver.solve(assumptions=chosen + ex):
            return None
        model = set(solver.get_model())
    table = [-1] * len(old)
    for i, v in enumerate(selected):
        table[v] = next(c for c in range(9) if lit(i, c) in model)
    return table


def verify(table: list[int], old: list[int], edges: set[Edge], keep: set[int], forbid: set[Edge]) -> None:
    """Independent exact colour, reciprocity and cap-attachment checks."""
    require(len(table) == len(old), "wrong table length")
    require(all(type(c) is int and 0 <= c <= 8 if i in keep else c == -1 for i, c in enumerate(table)), "invalid mask")
    require(all(table[i] == i for i in BASE), "anchor recoloured")
    require(all(c in (a, RESERVE, -1) or {a, c} == PAIR for a, c in zip(old, table, strict=True)), "wrong swap pair")
    require(all(table[i] != c for i, c in forbid), "forbidden cap colour")
    for i, j in edges:
        if i in keep and j in keep:
            require(table[i] != table[j], "monochromatic unit edge")
            a, b = old[i], old[j]
            if a != b:
                require((table[i] == b) == (table[j] == a), "bad reciprocity")


def main() -> None:
    """Verify the axial extension and the two masked lateral-cap tables."""
    command = argv[1:]
    require(command in ([], ["--axis"], ["--inspect"], ["--build"], ["--mutate"]), "unknown arguments")
    kind: Kind = "axis" if command == ["--axis"] else "cap" if command else "both"
    points, old, edges = exact_data()
    possible, axial, admitted = screen(points, kind=kind)
    if kind != "cap":
        require(not any(axial), "axial band has a potential edge")
        print("Axial tubes: 0 compatible far neighbours")
    if kind == "axis":
        return
    masks = [forbidden(points, old, a, s) for s, a in zip((-1, 1), possible, strict=True)]
    print(f"Lateral caps: allowed {[len(a) for a in admitted]}, possible {[len(a) for a in possible]}, forbidden {[len(a) for a in masks]}")
    name = Path(__file__).with_name("pole_tables.json")
    if command == ["--inspect"]:
        original: list[int] = json.loads((ORIGIN / "pool3_single_col.json").read_text(encoding="utf-8"))
        for mask in masks:
            print(f"Inherited table violations: {Counter(j for i, j in mask if original[i] == j)}")
        return
    if command == ["--build"]:
        tables = []
        for keep, mask in zip(admitted, masks, strict=True):
            table = synthesize(old, edges, keep, mask)
            if table is None:
                raise ValueError("conservative masked table unsatisfiable; no geometric conclusion")
            tables.append(table)
        name.write_text(json.dumps(tables, separators=(",", ":")) + "\n", encoding="utf-8")
    else:
        tables = json.loads(name.read_text(encoding="utf-8"))
    require(len(tables) == 2, "wrong table count")
    if command == ["--mutate"]:
        i, j = min((i, j) for i, j in masks[0] if i in admitted[0] and old[i] == j)
        tables[0][i] = j
    for row, keep, mask in zip(tables, admitted, masks, strict=True):
        verify(row, old, edges, keep, mask)
    print("Both lateral caps retain the one-pair {1,5} patch")


if __name__ == "__main__":
    main()
