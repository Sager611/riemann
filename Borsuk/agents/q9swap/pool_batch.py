"""Batch screen on jung8's exact unit graph; geometry certified separately."""

import json
from collections.abc import Iterator
from fractions import Fraction as Q
from pathlib import Path
from sys import argv
from typing import NotRequired, TypeAlias, TypedDict

from replay import require

Quad: TypeAlias = tuple[Q, Q]
Alg: TypeAlias = tuple[Q, Q, Q, Q]
Edge: TypeAlias = tuple[int, int]
Coord: TypeAlias = tuple[tuple[Alg, ...], Alg]
POOL_DIR = Path(__file__).resolve().parent.parent / "jung8" / "sat"


class RawPool(TypedDict):
    """Stored exact points and contact labels."""

    points: list[tuple[list[list[str]], list[str]]]
    unit: list[Edge]
    far: NotRequired[list[Edge]]


BASE = range(8)
COLS = range(9)


def sign2(x: Quad) -> int:
    """Sign in Q(sqrt(6))."""
    a, b = x
    if a >= 0 and b >= 0:
        return int(a != 0 or b != 0)
    if a <= 0 and b <= 0:
        return -1
    v = a * a - 6 * b * b
    return ((v > 0) - (v < 0)) * ((a > 0) - (a < 0))


def sign(x: Alg) -> int:
    """Sign in Q(sqrt(6),sqrt(21)) by one squaring over Q(sqrt(6))."""
    a, b, c, d = x
    u, v = sign2((a, b)), sign2((c, d))
    if u * v >= 0:
        return u or v
    return u * sign2(
        (a * a + 6 * b * b - 21 * (c * c + 6 * d * d), 2 * (a * b - 21 * c * d))
    )


def sub(x: Alg, y: Alg) -> Alg:
    """Subtract field elements."""
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])


def load(
    filename: str = "pool.json",
) -> tuple[list[Coord], list[tuple[int, ...]], list[Edge], set[Edge]]:
    """Parse exact coordinates, nearest palettes and the stored graph."""
    data: RawPool = json.loads((POOL_DIR / filename).read_text(encoding="utf-8"))

    def q(v: list[str]) -> Alg:
        require(len(v) in (2, 4), "bad field element")
        if len(v) == 2:
            return Q(v[0]), Q(v[1]), Q(0), Q(0)
        return Q(v[0]), Q(v[1]), Q(v[2]), Q(v[3])

    points = [(tuple(q(c) for c in mu), q(s)) for mu, s in data["points"]]
    palettes = [
        tuple(j for j in BASE if all(sign(sub(mu[j], t)) >= 0 for t in mu))
        for mu, _ in points
    ]
    return (
        points,
        palettes,
        [(i, j) for i, j in data["unit"]],
        {(i, j) for i, j in data.get("far", [])},
    )


def lit(v: int, c: int) -> int:
    """Colour literal."""
    return 1 + 9 * v + c


def single_pair(labels: list[int]) -> Iterator[list[int]]:
    """At most one pair can carry a base-to-base colour change."""
    pairs = [(a, b) for a in BASE for b in range(a + 1, len(BASE))]
    gate = {ab: 11 * len(labels) + k + 1 for k, ab in enumerate(pairs)}
    for k, ab in enumerate(pairs):
        for cd in pairs[k + 1 :]:
            yield [-gate[ab], -gate[cd]]
    for v, a in enumerate(labels):
        for c in BASE:
            if c != a:
                yield [-lit(v, c), gate[min(c, a), max(c, a)]]


def clauses(
    labels: list[int], edges: list[Edge], chosen: list[int], ex: list[int]
) -> Iterator[list[int]]:
    """Proper colours and reciprocal exterior transfers."""
    for v in range(len(labels)):
        yield [lit(v, c) for c in COLS]
        for c in COLS:
            for d in range(c + 1, len(COLS)):
                yield [-lit(v, c), -lit(v, d)]
    for v in BASE:
        yield [lit(v, v)]
    for i, j in edges:
        gate = [-chosen[i], -chosen[j]]
        for c in COLS:
            yield [*gate, -lit(i, c), -lit(j, c)]
        a, b = labels[i], labels[j]
        if a != b:
            gate += [-ex[i], -ex[j]]
            yield [*gate, -lit(i, b), lit(j, a)]
            yield [*gate, -lit(j, a), lit(i, b)]


def main() -> None:
    """Test the strongest universal table and diagnose a negative core."""
    from pysat.solvers import Solver  # noqa: PLC0415

    require(
        argv[1:] in ([], ["--robust"], ["--p3"], ["--p3-single"]), "unknown arguments"
    )
    robust = argv[1:] == ["--robust"]
    rotated = argv[1:] in (["--p3"], ["--p3-single"])
    single = argv[1:] == ["--p3-single"]
    points, palettes, unit, far = load("pool3.json" if rotated else "pool.json")
    slots: list[list[int]] = []
    origin: list[tuple[int, int]] = []
    for v, pal in enumerate(palettes):
        first = len(origin)
        if abs(points[v][1][0]) != Q(3, 4) or any(points[v][1][1:]):
            origin.extend((v, c) for c in (pal if robust else pal[:1]))
        slots.append(list(range(first, len(origin))))
    labels = [c for _, c in origin]
    edges = [(i, j) for u, v in unit for i in slots[u] for j in slots[v]]
    n = len(labels)
    chosen = [9 * n + i + 1 for i in range(n)]
    ex = [10 * n + i + 1 for i in range(n)]
    with Solver(name="cadical195") as solver:
        if single:
            solver.append_formula(single_pair(labels))
        solver.append_formula(clauses(labels, edges, chosen, ex))
        if solver.solve(assumptions=chosen + ex):
            model = set(solver.get_model())
            out = [next(c for c in COLS if lit(v, c) in model) for v in range(n)]
            require(all(out[v] == v for v in BASE), "anchor recoloured")
            for i, j in edges:
                require(out[i] != out[j], "improper unit edge")
                a, b = labels[i], labels[j]
                if a != b:
                    require((out[i] == b) == (out[j] == a), "transfer mismatch")
            filename = "pool_robust_col.json" if robust else "pool_batch_col.json"
            if rotated:
                filename = "pool3_single_col.json" if single else "pool3_batch_col.json"
            Path(__file__).with_name(filename).write_text(
                json.dumps(out) + "\n", encoding="utf-8"
            )
            print(f"Universal batch colouring: {n} slots, {len(edges)} unit edges")
            return
        core = set(solver.get_core())
        used = {v for v in range(n) if chosen[v] in core}
        frozen = {v for v in used if ex[v] in core}
        protos = {origin[v][0] for v in used}
        nfar = sum(i in protos and j in protos for i, j in far)
        bad_frozen = {
            v
            for i, j in edges
            if i in used and j in used and labels[i] == labels[j]
            for v in (i, j)
        } & frozen
        payload = {
            "chosen": [origin[v] for v in sorted(used)],
            "frozen": [origin[v] for v in sorted(frozen)],
        }
        core_name = "pool3_batch_core.json" if rotated else "pool_batch_core.json"
        output = Path(__file__).with_name(
            "pool3_single_core.json" if single else core_name
        )
        output.write_text(json.dumps(payload) + "\n", encoding="utf-8")
        print(f"No universal table: {len(used)} slots ({len(protos)} protos).")
        print(f"{nfar} stored far pairs; {len(bad_frozen)} purported frozen active.")


if __name__ == "__main__":
    main()
