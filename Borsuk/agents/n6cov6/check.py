"""Exact replay of circle-compatible opposite-axis loan failures and repairs."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt


type Vec = tuple[Q, ...]
H = tuple(tuple(map(Q, h)) for h in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))
SEEDS = (
    (183451, 183451, -182330, -243704, -244459, 121201),
    (102214, 102214, 353553, 282499, 283619, -258106),
    (-119665, -118545, -215632, -246959, 288644, 287524),
    (-560, 452722, -560, 102392, -237609, -175318),
)


def require(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(message)


def plus(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(t: Q, a: Vec) -> Vec:
    return tuple(t * x for x in a)


def diff(a: Vec, b: Vec) -> Vec:
    return plus(a, scale(Q(-1), b))


def dot(a: Vec, b: Vec) -> Q:
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def sq(a: Vec) -> Q:
    return dot(a, a)


def cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def best(a: Vec, sites: tuple[Vec, ...]) -> tuple[int, ...]:
    scores = tuple(dot(a, s) for s in sites)
    return tuple(i for i, s in enumerate(scores) if s == max(scores))


def align(roll: int) -> tuple[Vec, ...]:
    sites = tuple(scale(Q(-1), h) for h in H)
    if roll == 0:
        return sites
    require(roll == -60, "unsupported roll")
    return tuple(scale(Q(1, 2), plus(diff(v, cross(H[0], v)), scale(dot(v, H[0]) / 3, H[0]))) for v in sites)


def root_bounds(a: int, b: int) -> tuple[Q, Q]:
    d = 10**12
    n = isqrt(d * d * a // b)
    lo, hi = Q(n, d), Q(n + 1, d)
    require(lo**2 <= Q(a, b) < hi**2, "invalid root enclosure")
    return lo, hi


def stereo(d: Vec) -> Vec:
    t = scale(1 / (1 + d[-1]), d[:-1])
    p = sq(t)
    return scale(1 / (1 + p), (*scale(Q(2), t), 1 - p))


def verify_extension(points: tuple[Vec, ...], edges: frozenset[tuple[int, int]]) -> None:
    one_over_root2 = root_bounds(1, 2)
    lens_z = tuple(Q(201, 1000) - v / 50 for v in root_bounds(519, 1))
    center = scale(Q(3, 100), H[0]) + scale(Q(201, 1000), H[0])
    for i, p in enumerate(points):
        w, b = p[:3], p[3:]
        require(sq(p) < Q(3, 8) and sq(b) > Q(5, 32)**2, f"norm or height at {i}")
        for j, h in enumerate(H):
            require(all(sq(p) + Q(3, 8) - c * dot(w, h) < 1 for c in one_over_root2), f"contact {i}/{j}")
        tangent = plus(b, scale(Q(1, 7), w))
        perp = diff(tangent, scale(dot(tangent, H[0]) / 3, H[0]))
        spare = Q(3, 4) - sq(diff(p, center))
        require(spare > 0 and spare**2 > Q(49, 50) * sq(perp), f"full circle at {i}")
        for v0 in set(permutations((9, 9, -18))):
            v = tuple(Q(u, 500) for u in v0)
            for z in lens_z:
                lens = diff(scale(Q(13, 100), H[0]), scale(Q(7), v)) + plus(scale(z, H[0]), v)
                require(sq(diff(p, lens)) < 1, f"lens at {i}")
    for i, j in combinations(range(len(points)), 2):
        d2 = sq(diff(points[i], points[j]))
        if (i, j) in edges:
            require(d2 == 1, f"missing unit edge {i}-{j}")
        else:
            require(d2 < 1, f"not strictly short {i}-{j}")


def main() -> None:
    p = ArgumentParser()
    p.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    seeds = tuple(tuple(Q(v, 10**6) for v in row) for row in SEEDS)
    a = seeds[0]
    x = plus(a, stereo(diff(seeds[1], seeds[0])))
    y = plus(x, stereo(diff(seeds[2], seeds[1])))
    d = stereo(diff(seeds[3], seeds[2]))
    b = plus(y, scale(Q(99999, 100000) if args.mutate else Q(1), d))
    points = a, x, y, b
    edges = frozenset(((0, 1), (1, 2), (2, 3)))
    verify_extension(points, edges)
    contacts = tuple(best(pt[:3], H) for pt in points)
    bad = tuple(best(pt[3:], align(-60)) for pt in points)
    good = tuple(best(pt[3:], align(0)) for pt in points)
    require(contacts == ((0,), (0,), (2,), (2,)), f"wrong contact lists: {contacts}")
    require(bad == ((0,), (1,), (1,), (0,)), f"wrong bad-roll lists: {bad}")
    require(len(good[1]) == len(good[2]) == 1 and 0 not in good[1] + good[2] and good[1] != good[2], f"no dedicated split: {good}")
    print(f"Exact fork fails, alignment repairs; cones {good}")


if __name__ == "__main__":
    main()
