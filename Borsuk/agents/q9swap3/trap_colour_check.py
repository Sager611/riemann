"""Exact universally safe colour at the four neutral traps and their convex hull."""

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

from chain_check import B, Box, I, add, d2, dot, fixture, require, scale, sub
from neutral_trap_geometry import traps

DEN = 100_000
R = Q(1, 10**5)


def sup_abs(x: I) -> Q:
    """Upper bound the absolute value on a closed rational interval."""
    return max(abs(x.lo), abs(x.hi))


def safe(pts: list[Box], target: Box, weights: tuple[tuple[int, int], ...], ties: tuple[tuple[int, int], ...],
         hue: int = 3) -> Q:
    """Subtract unit-ball bounds and positive multiples of mu[j]-mu[hue] <= 0."""
    total = sum(w for _, w in weights)
    require(min(w for _, w in weights) > 0, "invalid compatibility multipliers")
    require(all(j != hue and 0 <= j < 8 and w >= 0 for j, w in ties), "invalid label multipliers")
    centre = (I.p(0),) * 9
    constant = dot(target, target)
    for i, w in weights:
        h = I.p(Q(w, total))
        centre = add(centre, scale(pts[i], h))
        constant = constant - h * dot(pts[i], pts[i])
    delta = sub(centre, target)
    f = list(delta[:8])
    for i, w in ties:
        h = I.p(Q(w, DEN))
        f[i] = f[i] - h
        f[hue] = f[hue] + h
    return 1 + (constant + f[0]).hi + sum(sup_abs(x - f[0]) for x in f[1:]) + 2 * (1 - B) * sup_abs(delta[8])


def main() -> None:
    """Check a strict cap for label 3; convexity and a small thickening preserve it."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    pts, _, _, _ = fixture(mutate=False)
    z = traps(pts)
    a = ((2, 12290), (7, 72), (8, 15221), (43, 72417)) if not argv[1:] else ((8, DEN),)
    p = safe(pts, z[0], a, ((0, 2436), (1, 6559), (5, 9286), (6, 128)))
    q = safe(pts, z[1], ((2, 12290), (6, 72), (8, 15221), (45, 72417)), ((0, 2436), (1, 6559), (4, 9286), (7, 128)))
    require(max(p, q) < Q(99, 100), "missing universal hue-3 safety margin")
    require(max(d2(a, b).hi for a, b in combinations(z, 2)) < Q(99, 100), "traps are not an independent colour class")
    require(Q(99, 100) + 4 * R + 4 * R**2 < Q(9999, 10000), "thickening uses up the margin")
    print(f"Universal hue-3 cap: {float(max(p, q)):.8f}; enlarged trap hull is independently short")


if __name__ == "__main__":
    main()
