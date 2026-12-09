"""Batch screen on jung8's exact unit graph; geometry certified separately."""

import json
from fractions import Fraction as Q
from pathlib import Path
from sys import argv
from typing import TypeAlias

from pysat.solvers import Solver

from replay import require

Quad: TypeAlias = tuple[Q, Q]
Edge: TypeAlias = tuple[int, int]
Coord: TypeAlias = tuple[tuple[Quad, ...], Quad]
POOL = Path(__file__).resolve().parent.parent / "jung8" / "sat" / "pool.json"
BASE = range(8)
COLS = range(9)


def sign(x: Quad) -> int:
    """Sign in Q(sqrt(6))."""
    a, b = x
    if a >= 0 and b >= 0:
        return int(a != 0 or b != 0)
    if a <= 0 and b <= 0:
        return -1
    v = a * a - 6 * b * b
    return ((v > 0) - (v < 0)) * ((a > 0) - (a < 0))


def sub(x: Quad, y: Quad) -> Quad:
    """Subtract field elements."""
    return (x[0] - y[0], x[1] - y[1])


def load() -> tuple[list[Coord], list[tuple[int, ...]], list[Edge], set[Edge]]:
    """Parse exact coordinates, nearest palettes and the stored graph."""
    data = json.loads(POOL.read_text(encoding="utf-8"))

    def q(v: tuple[str, str]) -> Quad:
        return Q(v[0]), Q(v[1])

    points = [(tuple(q(c) for c in mu), q(s)) for mu, s in data["points"]]
    palettes = [tuple(j for j in BASE if all(sign(sub(mu[j], t)) >= 0 for t in mu))
                for mu, _ in points]
    return points, palettes, [(i, j) for i, j in data["unit"]], {
        (i, j) for i, j in data["far"]
    }


def lit(v: int, c: int) -> int:
    """Colour literal."""
    return 1 + 9 * v + c


def main() -> None:
    """Test the strongest universal table and diagnose a negative core."""
    require(argv[1:] in ([], ["--robust"]), "unknown arguments")
    robust = bool(argv[1:])
    _, palettes, unit, far = load()
    slots: list[list[int]] = []
    origin: list[tuple[int, int]] = []
    for v, pal in enumerate(palettes):
        first = len(origin)
        origin.extend((v, c) for c in (pal if robust else pal[:1]))
        slots.append(list(range(first, len(origin))))
    labels = [c for _, c in origin]
    edges = [(i, j) for u, v in unit for i in slots[u] for j in slots[v]]
    n = len(labels)
    chosen = [9 * n + i + 1 for i in range(n)]
    ex = [10 * n + i + 1 for i in range(n)]
    with Solver(name="cadical195") as solver:
        for v in range(n):
            solver.add_clause([lit(v, c) for c in COLS])
            for c in COLS:
                for d in range(c + 1, len(COLS)):
                    solver.add_clause([-lit(v, c), -lit(v, d)])
        for v in BASE:
            solver.add_clause([lit(v, v)])
        for i, j in edges:
            gate = [-chosen[i], -chosen[j]]
            for c in COLS:
                solver.add_clause([*gate, -lit(i, c), -lit(j, c)])
            a, b = labels[i], labels[j]
            if a != b:
                gate += [-ex[i], -ex[j]]
                solver.add_clause([*gate, -lit(i, b), lit(j, a)])
                solver.add_clause([*gate, -lit(j, a), lit(i, b)])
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
            Path(__file__).with_name(filename).write_text(json.dumps(out) + "\n", encoding="utf-8")
            print(f"Universal batch colouring: {n} slots, {len(edges)} unit edges")
            return
        core = set(solver.get_core())
        used = {v for v in range(n) if chosen[v] in core}
        frozen = {v for v in used if ex[v] in core}
        protos = {origin[v][0] for v in used}
        nfar = sum(i in protos and j in protos for i, j in far)
        bad_frozen = {v for i, j in edges if i in used and j in used and labels[i] == labels[j]
                      for v in (i, j)} & frozen
        print(f"No universal table: {len(used)} slots ({len(protos)} protos), "
              f"{nfar} incompatible pairs, {len(bad_frozen)} frozen mistaken as active")


if __name__ == "__main__":
    main()
