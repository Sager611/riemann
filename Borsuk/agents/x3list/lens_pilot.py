"""Bounded directional pilot: attach independent radius-1/2 witnesses to the tube."""

# ruff: noqa: INP001
from itertools import product
from math import cos, isqrt, radians, sin, sqrt
from sys import stdout

from fans import SCALE, Point, _d2, _far, _orbit, geometry, graph, require
from loans import search
from phase_pilot import split, tube


def _quad_direction(w: int, b: int, ratio: float) -> Point:
    x, y = radians(w), radians(b)
    k = 2 / sqrt(3)
    a = round(10**4 * (cos(x) + sin(x) / sqrt(3)))
    c = round(10**4 * k * sin(x))
    d = round(10**4 * ratio * (cos(y) + sin(y) / sqrt(3)))
    e = round(10**4 * ratio * k * sin(y))
    return a, c, d, e


def _attach(v: Point, base: tuple[Point, ...]) -> Point:
    zero = (0, 0, 0, 0)
    a = _d2(v, zero)
    u = isqrt((3 * SCALE**2) // (4 * a))
    for y in base:
        yy = _d2(y, zero)
        dot2 = a + yy - _d2(v, y)
        u = min(u, (dot2 + isqrt(dot2**2 + 4*a*(3*SCALE**2 - yy))) // (2*a))
    return v[0]*u, v[1]*u, v[2]*u, v[3]*u


def _main() -> None:
    pts = tube(20, 3)
    patch, ext = split(pts)
    base = pts + _orbit((SCALE, 0, 0, 0))
    witnesses: set[Point] = set()
    directions = product((-55, -30, 0, 30, 55), range(5, 360, 15), (0.65, 1., 1.6))
    for w, b, ratio in directions:
        p = _attach(_quad_direction(w, b, ratio), base)
        if 16 * (p[2]**2 - p[2]*p[3] + p[3]**2) > 3*SCALE**2 and any(
            _far(p, y) for y in patch
        ):
            witnesses.update(_orbit(p))
    require(not set(pts) & witnesses, "new points")
    require(all(4*_d2(p, (0, 0, 0, 0)) <= 3*SCALE**2 for p in witnesses), "half ball")
    patch += tuple(sorted(witnesses))
    o, li = geometry(patch, ext)
    edges = graph(patch)
    sol, counts, compatible = search(patch, o, edges, li)
    stdout.write(f"lens: {len(witnesses)} witnesses, {len(edges)} edges; "
                 f"options={counts}, checked={compatible}, SAT={sol is not None}\n")
    require(sol is not None, "lens control")


if __name__ == "__main__":
    _main()
