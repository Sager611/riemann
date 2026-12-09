#!/usr/bin/env python3
"""Numerical azimuth screen only; not a proof of frame coverage."""
from itertools import product
from math import atan2, cos, pi, sin, sqrt
from random import Random

type V = tuple[float, float, float]

SITE: tuple[V, ...] = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def dot(x: V, y: V) -> float:
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def sub(x: V, y: V) -> V:
    return x[0]-y[0], x[1]-y[1], x[2]-y[2]


def scale(x: V, k: float) -> V:
    return x[0]*k, x[1]*k, x[2]*k


def norm(x: V) -> V:
    return scale(x, 1/sqrt(dot(x, x)))


def cross(x: V, y: V) -> V:
    return x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0]


CONES = tuple(tuple(sub(f, g) for k, g in enumerate(SITE) if j != k) for j, f in enumerate(SITE))


def circle_margins(planes: list[tuple[float, float, float]]) -> float:
    # Candidate maxima of the lower envelope of a*cos+b*sin+c, incl. pair crossings.
    angles = [0.0]
    for i, (a, b, c) in enumerate(planes):
        angles.extend((atan2(b, a), atan2(b, a)+pi))
        for aa, bb, cc in planes[:i]:
            x, y, z = a-aa, b-bb, cc-c
            r = sqrt(x*x+y*y)
            if r > 0 and abs(z) <= r:
                d = atan2(sqrt(max(0, r*r-z*z)), z)
                angles.extend((atan2(y, x)-d, atan2(y, x)+d))
    return max(min(a*cos(th)+b*sin(th)+c for a, b, c in planes) for th in angles)


def margin(n: V, a: float) -> tuple[float, float, float]:
    ref: V = (1, 0, 0) if abs(n[0]) < 0.8 else (0, 1, 0)
    v = norm(cross(n, ref))
    w = cross(n, v)
    b = sqrt(1-a*a)
    direct, fork = float('-inf'), float('-inf')
    rings: list[list[tuple[float, float, float]]] = []
    risks: list[float] = []
    hit_margins: list[float] = []
    for s in (1, -1):
        p = scale(n, s)
        # p is borrowed pole, q = -a p - b y; y in plane n^perp.
        hit = [(-b*dot(m, v), -b*dot(m, w), -a*dot(m, p)) for m in CONES[0]]
        rings.append(hit)
        h = circle_margins(hit)
        hit_margins.append(h)
        direct = max(direct, min(min(dot(m, p) for m in CONES[0]), h))
    for s in (1, -1):
        p = scale(n, s)
        risk = min(dot(m, p) for m in CONES[0])
        for j in range(1, 4):
            ycond = [(dot(m, v), dot(m, w), 0.0) for m in CONES[j]]
            qcond = [(-b*dot(m, v), -b*dot(m, w), -a*dot(m, p)) for m in CONES[j]]
            near = min(dot(m, p) for m in CONES[j])
            fork = max(fork, min(near, circle_margins(rings[(1-s)//2]+ycond)))
            yhit = max(circle_margins(ring+ycond) for ring in rings)
            risk = max(risk, min(near, max(circle_margins(qcond), yhit)))
        risks.append(risk)
    escape = min(max(risks[0], hit_margins[1]), max(risks[1], hit_margins[0]), max(risks))
    return direct, fork, escape


def main() -> None:
    axes = [norm((x, y, z)) for x, y, z in product(range(-1, 2), repeat=3) if (x, y, z) != (0, 0, 0)]
    rng = Random(128)
    axes.extend(norm((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))) for _ in range(256-len(axes)))
    for alpha in (0.5, 1/sqrt(3), 1/sqrt(2)):
        failed = 0
        direct_only = 0
        worst = (float('inf'), (0.0, 0.0, 0.0))
        escape = (float('inf'), (0.0, 0.0, 0.0))
        for n in axes:
            d, f, e = margin(n, alpha)
            escape = min(escape, (e, n))
            best = max(d, f)
            failed += best < -1e-9
            direct_only += d > 1e-9 and f < -1e-9
            worst = min(worst, (best, n))
        print(f"alpha={alpha:.8f}: gaps {failed}/{len(axes)}, direct-only {direct_only}, worst {worst}; cheapest sufficient escape {escape}")


if __name__ == "__main__":
    main()
