#!/usr/bin/env python3
"""Replay an exact far-graph certificate; input header `dimension grid`, then numerator rows."""

import argparse
import subprocess
from collections.abc import Sequence
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1] / ".scratch" / "tools"
KISSAT = TOOLS / "kissat" / "build" / "kissat"
DRAT = TOOLS / "drat-trim" / "drat-trim"
Point = tuple[int, ...]
Edge = tuple[int, int]


def q3_sign(a: int, b: int) -> int:
    """Sign of a + b√3."""
    if (a >= 0 and b >= 0) or (a <= 0 and b <= 0):
        return int(a > 0 or b > 0) - int(a < 0 or b < 0)
    delta = a * a - 3 * b * b
    return (1 if a > 0 else -1) * (int(delta > 0) - int(delta < 0))


def read_points(path: Path) -> tuple[int, int, list[Point]]:
    with path.open() as source:
        n, grid = map(int, source.readline().split())
        points = [tuple(map(int, row.split())) for row in source if row.strip()]
    if n not in (6, 7, 8) or grid <= 0 or any(len(p) != n for p in points):
        raise ValueError("invalid dimension, denominator or row width")
    if len(set(points)) != len(points):
        raise ValueError("duplicate points")
    return n, grid, points


def far_edges(points: Sequence[Point], grid: int, t2: Fraction) -> list[Edge]:
    """Check admissibility, then return all edges at squared distance ≥ t2."""
    if not 0 < t2 <= 1:
        raise ValueError("threshold must satisfy 0 < T² ≤ 1")
    g2 = grid * grid
    num, den = t2.as_integer_ratio()
    edges = [(0, 1), (0, 2), (1, 2)]  # Exact contacts appear implicitly, first.
    for i, p in enumerate(points, 3):
        s = sum(v * v for v in p)
        if 3 * s > g2:
            raise ValueError(f"point {i} outside enclosing ball")
        x, y = p[:2]
        base = 3 * s + g2
        # 3g² times squared distances to (0,√3/3), (−1/2,−√3/6), (1/2,−√3/6).
        parts = [(base, -2 * grid * y), (base + 3 * grid * x, grid * y),
                 (base - 3 * grid * x, grid * y)]
        for j, (a, b) in enumerate(parts):
            if q3_sign(a - 3 * g2, b) > 0:
                raise ValueError(f"pair {j},{i} exceeds diameter 1")
            if q3_sign(a * den - 3 * num * g2, b * den) >= 0:
                edges.append((j, i))
    for (i, p), (j, q) in combinations(enumerate(points, 3), 2):
        s = sum((a - b) ** 2 for a, b in zip(p, q, strict=True))
        if s > g2:
            raise ValueError(f"pair {i},{j} exceeds diameter 1")
        if s * den >= num * g2:
            edges.append((i, j))
    return edges


def cnf(path: Path, size: int, colours: int, edges: Sequence[Edge]) -> None:
    """Encode one or more colours per point and forbid sharing along edges."""
    with path.open("w") as out:
        print(f"p cnf {size * colours} {size + 3 + colours * len(edges)}", file=out)
        for i in range(size):
            print(*range(i * colours + 1, (i + 1) * colours + 1), 0, file=out)
        for i, j in edges:
            for c in range(1, colours + 1):
                print(-(i * colours + c), -(j * colours + c), 0, file=out)
        for i in range(3):
            print(i * (colours + 1) + 1, 0, file=out)


def replay(path: Path, t2: Fraction, limit: int) -> None:
    """Validate integer geometry and a fresh Kissat proof using drat-trim."""
    n, grid, points = read_points(path)
    size = len(points) + 3
    edges = far_edges(points, grid, t2)
    print(f"admissible n={n} N={size} K={n + 1} T²={t2} edges={len(edges)}", flush=True)
    with TemporaryDirectory(dir=HERE, prefix=".replay-") as directory:
        formula, proof = Path(directory) / "far.cnf", Path(directory) / "far.drat"
        cnf(formula, size, n + 1, edges)
        solver = subprocess.run(
            [KISSAT, "-q", "-n", f"--time={limit}", formula, proof], check=False,
        )
        print(f"kissat exit {solver.returncode}; proof bytes {proof.stat().st_size}", flush=True)
        if solver.returncode != 20:
            raise ValueError("no UNSAT proof")
        check = subprocess.run(
            [DRAT, formula, proof, "-i", "-t", str(limit)],
            check=False, capture_output=True, text=True,
        )
        verdict = [line.strip() for line in check.stdout.splitlines() if line.startswith("s ")]
        if check.returncode != 0 or verdict != ["s VERIFIED"]:
            raise ValueError(f"drat-trim exit {check.returncode}, {verdict}")
    print("CERTIFIED: drat-trim s VERIFIED")


def main() -> None:
    """Parse certificate pathname and squared threshold."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("points", type=Path)
    parser.add_argument("t2", type=Fraction)
    parser.add_argument("--limit", type=int, default=180)
    args = parser.parse_args()
    try:
        replay(args.points, args.t2, args.limit)
    except (ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
