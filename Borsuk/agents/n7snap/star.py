"""Exact contact-star pilots. Run from repo root: star.py signed|simplex|tiny.

A ray v represents -p0/2 + v/(2|v|) in p0^perp, using R^6 or the
sum-zero hyperplane of R^7. The first antipodal pair forms p1,p2.
The apex p0 joins the entire graph, so 8-colourability is exactly
7-colourability of the spherical far graph.
"""
import os as _paths_os
from shutil import which as _paths_which

from collections.abc import Iterable
from itertools import combinations, product
from math import gcd
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

Vec = tuple[int, ...]
KISSAT = Path((_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')))
DRAT_TRIM = Path((_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim')))


def dot(v: Vec, w: Vec) -> int:
    return sum(a * b for a, b in zip(v, w, strict=True))


def far(ab: int, aa: int, bb: int) -> bool:
    # d(x,y)^2 = (1 - ab/sqrt(aa*bb))/2, threshold (23/25)^2.
    return ab < 0 and (625 * ab) ** 2 >= 433**2 * aa * bb


def normed(raw: Iterable[Vec]) -> list[Vec]:
    rays: set[Vec] = set()
    for v in raw:
        if g := gcd(*v):
            rays.add(tuple(a // g for a in v))
    return sorted(rays)


def simplex_rays() -> Iterable[Vec]:
    for a in product((-1, 0, 1), repeat=7):
        counts = sorted(a.count(j) for j in (-1, 0, 1))
        if counts[0] == 0 or counts in ([1, 2, 4], [2, 2, 3]):
            yield tuple(7 * x - sum(a) for x in a)


def vertices(name: str) -> list[Vec]:
    if name == "signed":
        return normed(product((-1, 0, 1), repeat=6))
    if name == "simplex":
        points = normed(simplex_rays())
        if any(sum(v) != 0 for v in points):
            raise ValueError("not in the contact-star hyperplane")
        return points
    if name == "tiny":
        return [(-1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)]
    raise ValueError(name)


def encode(points: list[Vec], path: Path) -> list[tuple[int, int]]:
    norms = [dot(v, v) for v in points]
    n = len(points)
    if (not 2 <= n <= 1500 or min(norms) <= 0 or len(set(points)) != n
            or any(len(v) not in (6, 7) for v in points)):
        raise ValueError("invalid pilot input")
    edges = [(i, j) for i, j in combinations(range(n), 2)
             if far(dot(points[i], points[j]), norms[i], norms[j])]
    try:
        anchor = points.index(tuple(-a for a in points[0]))
    except ValueError as exc:
        raise ValueError("missing antipode of the first ray") from exc
    if (0, anchor) not in edges:
        raise ValueError("anchor antipodes not adjacent")
    with path.open("w", encoding="ascii") as f:
        f.write(f"p cnf {7*n} {22*n + 7*len(edges) + 2}\n1 0\n{7*anchor+2} 0\n")
        for i in range(n):
            cs = range(7*i + 1, 7*i + 8)
            f.write(" ".join(map(str, cs)) + " 0\n")
            for a, b in combinations(cs, 2):
                f.write(f"{-a} {-b} 0\n")
        for i, j in edges:
            for c in range(1, 8):
                f.write(f"{-7*i-c} {-7*j-c} 0\n")
    return edges


def main(name: str) -> None:
    points = vertices(name)
    home = Path(__file__).resolve().parent
    with TemporaryDirectory(prefix="star_", dir=home) as tmp:
        cnf = Path(tmp) / "input.cnf"
        drat = Path(tmp) / "proof.drat"
        edges = encode(points, cnf)
        print(f"{name}: {len(points)} rays, {len(edges)} far edges", flush=True)
        if name == "tiny" and edges != [(0, 1)]:
            raise RuntimeError("tiny expected one edge")
        result = run([str(KISSAT), "-q", str(cnf), str(drat)], capture_output=True, text=True)
        if result.returncode == 10:
            model = {int(lit) for line in result.stdout.splitlines() if line.startswith("v ")
                     for lit in line.split()[1:] if int(lit) > 0}
            colours = [[c for c in range(1, 8) if 7*i + c in model] for i in range(len(points))]
            if any(len(cs) != 1 for cs in colours) or any(colours[i] == colours[j] for i, j in edges):
                raise RuntimeError("invalid SAT model")
            print("SAT; model checked")
        elif result.returncode == 20:
            proof = run([str(DRAT_TRIM), str(cnf), str(drat)], capture_output=True, text=True)
            if proof.returncode != 0 or "s VERIFIED" not in proof.stdout.splitlines():
                raise RuntimeError("DRAT not verified")
            print("UNSAT; DRAT verified")
        else:
            raise RuntimeError(f"kissat exit {result.returncode}: {result.stderr[-300:]}")


if __name__ == "__main__":
    main(argv[1])
