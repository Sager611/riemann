"""Exact regular-simplex radial face pair constraints for one weight template."""
# /// script
# dependencies = ["python-sat"]
# ///

from itertools import combinations
from json import dumps, loads
from pathlib import Path
from sys import argv, stdout

from check_triple import ALL, C_DEN, C_NUM, Ray, geq
from pysat.solvers import Solver  # type: ignore[import-untyped]

N = 7
G_NUM, G_DEN = C_DEN**2 - 2 * C_NUM**2, C_DEN**2
WEIGHTS = {3: (38, 24), 4: (31, 19), 5: (26, 16)}


def ray(a: int, high: int) -> Ray:
    """Take a regular-simplex radial direction with the given high support."""
    p, q = WEIGHTS.get(a.bit_count(), (1, 1))
    w = tuple((p if high & (1 << k) else q) if a & (1 << k) else 0 for k in range(N))
    return tuple(N * x - sum(w) for x in w)


def options(a: int) -> tuple[Ray, ...]:
    """List admissible rays after the singleton-cap constraints."""
    high = (
        (0,)
        if a.bit_count() not in WEIGHTS
        else tuple(
            (1 << i) | (1 << j)
            for i, j in combinations(range(N), 2)
            if a & (1 << i) and a & (1 << j)
        )
    )
    vs = tuple(ray(1 << i, 0) for i in range(N) if a & (1 << i))
    return tuple(
        x
        for x in (ray(a, h) for h in high)
        if all(geq(x, v, G_NUM, G_DEN) for v in vs)
        and (
            len(vs) == 1 or all(geq(x, tuple(-t for t in v), -C_NUM, C_DEN) for v in vs)
        )
    )


def compatible(a: int, b: int, x: Ray, y: Ray) -> bool:
    """Check mandatory shared labels and disjoint coface palettes."""
    return (not a & b or geq(x, y, -C_NUM, C_DEN)) and (
        a | b != ALL or geq(x, tuple(-t for t in y), G_NUM, G_DEN)
    )


def replay(out: dict[int, Ray]) -> None:
    """Verify singleton bounds, exact face coordinates and face-only pairs."""
    masks = range(1, ALL)
    if set(out) != set(masks) or any(out[a] not in options(a) for a in masks):
        msg = "not one admissible ray per mask"
        raise ValueError(msg)
    for a, b in combinations(masks, 2):
        if not compatible(a, b, out[a], out[b]):
            msg = f"model violates pair {a}, {b}"
            raise ValueError(msg)
    stdout.write("VERIFIED radial face nodes and all face-only pair constraints\n")


def solve() -> dict[int, Ray] | None:
    """Solve finite pair constraints; exactly replay a positive model."""
    m = range(1, ALL)
    opts = {a: options(a) for a in m}
    rays: list[Ray] = [()]
    ids: dict[int, list[int]] = {}
    with Solver(name="cadical195") as solver:
        for a in m:
            nums = list(range(len(rays), len(rays) + len(opts[a])))
            ids[a] = nums
            rays.extend(opts[a])
            solver.add_clause(nums)
            for i, j in combinations(nums, 2):
                solver.add_clause([-i, -j])
        for a, b in combinations(m, 2):
            if a & b or a | b == ALL:
                for i in ids[a]:
                    for j in ids[b]:
                        if not compatible(a, b, rays[i], rays[j]):
                            solver.add_clause([-i, -j])
        stdout.write(f"{len(rays) - 1} candidates; {solver.nof_clauses()} clauses\n")
        if not solver.solve():
            return None
        vals: list[int] = solver.get_model()
    return select(ids, rays, set(vals))


def select(
    ids: dict[int, list[int]], rays: list[Ray], truth: set[int]
) -> dict[int, Ray]:
    """Require exactly one positively selected ray for every mask."""
    out = {}
    for a, choices in ids.items():
        sel = [rays[i] for i in choices if i in truth]
        if len(sel) != 1:
            msg = f"not exactly one at {a}"
            raise ValueError(msg)
        out[a] = sel[0]
    return out


def main() -> None:
    """Write only a replayed pair-feasible face candidate."""
    path = Path(__file__).with_name("face_candidate.json")
    if argv[1:] == ["--check"]:
        raw: dict[str, list[int]] = loads(path.read_text(encoding="ascii"))
        if not isinstance(raw, dict) or any(
            not isinstance(v, list) or any(type(x) is not int for x in v)
            for v in raw.values()
        ):
            msg = "invalid integer rays"
            raise ValueError(msg)
        out = {int(k): tuple(v) for k, v in raw.items()}
        if len(out) != len(raw):
            msg = "aliased mask"
            raise ValueError(msg)
        replay(out)
        return
    solved = solve()
    if solved is None:
        stdout.write("Solver UNSAT (weight template only; no proof trace)\n")
    else:
        replay(solved)
        path.write_text(dumps(solved) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
