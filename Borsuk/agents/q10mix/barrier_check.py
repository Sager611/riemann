"""Exact arithmetic for the R105 pole-net and contact-tip certificates."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

Vector = tuple[F, ...]
Orbit = tuple[Vector, F]
CONTACTS: tuple[Vector, ...] = (
    (F(1, 3), F(0)),
    (F(-1, 6), F(1, 2)),
    (F(-1, 6), F(-1, 2)),
)
W = (F(1, 12), F(1, 4))
V = (F(7, 30), F(-1, 10))
LEVELS = ((F(1, 20), F(99, 1000), F(1, 10)), (F(1, 40), F(49, 1000), F(1, 20)))


def require(valid: bool, label: str) -> None:
    if not valid:
        raise SystemExit(f"FAIL: {label}")


def norm2(x: Vector) -> F:
    return sum((v * v for v in x), F(0))


def mixed_dist2(x: Vector, y: Vector) -> F:
    # First coordinate is the coefficient of sqrt(3), the others are rational.
    return (
        norm2(tuple(a - b for a, b in zip(x, y, strict=True))) + 2 * (x[0] - y[0]) ** 2
    )


def orbit_bound(x: Orbit, y: Orbit) -> F:
    return mixed_dist2(x[0], y[0]) + (x[1] + y[1]) ** 2


def check_r105() -> None:
    a, b = (W, F(1, 2)), (V, F(2, 5))
    rings = (*((p, F(0)) for p in CONTACTS), a, b)
    require(
        max(orbit_bound(x, y) for x, y in combinations_with_replacement(rings, 2)) == 1,
        "R105 diameter",
    )
    require(
        all(mixed_dist2(p, (F(0), F(0))) + r * r == F(1, 3) for p, r in rings),
        "R105 radii",
    )
    require(
        all(mixed_dist2(p, q) == 1 for p, q in combinations(CONTACTS, 2)),
        "contact triangle",
    )
    require(all(sum(x) == 0 for x in zip(*CONTACTS, strict=True)), "contact centre")
    require(
        tuple(orbit_bound(a, (p, F(0))) for p in CONTACTS) == (F(1, 2), F(1, 2), 1),
        "first orbit contact distances",
    )


def sphere(s: F, t: F, sign: int) -> Vector:
    d = 1 + s * s + t * t
    return 2 * s / d, 2 * t / d, sign * (2 - d) / d


def nearest(x: Vector, mesh: int) -> Vector:
    s, t, z = x
    d = 1 + abs(z)
    return sphere(
        F(round(mesh * s / d), mesh), F(round(mesh * t / d), mesh), 1 if z >= 0 else -1
    )


def check_pole_net(mesh: int, target: F) -> F:
    eps = F(1, 50)
    radius = F(999, 2000)
    require(0 < radius < F(1, 2), "shrink orbit to keep only three contacts")
    require(mesh > 0 and F(2, mesh * mesh) <= eps * eps, "sphere rounding error")
    bands: list[tuple[F, F]] = []
    for a, lo, hi in LEVELS:
        sine, cosine = 2 * a / (1 + a * a), (1 - a * a) / (1 + a * a)
        require(sine * sine + cosine * cosine == 1, "unit latitude target")
        require(
            eps < lo and lo * lo <= 2 - 2 * cosine <= hi * hi and hi + eps < 1,
            "pole chord bounds",
        )
        require(sine * F(3, 5) > eps, "strict quarter after rounding")
        bands.append(
            (radius * (1 - (hi + eps) ** 2 / 2), radius * (1 - (lo - eps) ** 2 / 2))
        )
    low, high = bands
    require(
        0 < low[0] <= low[1] < high[0] <= high[1] <= radius, "disjoint height bands"
    )
    bound = 2 * low[0]
    require(bound > target, "lifted distance lower bound")

    # Exact spot check in two frames, on both sides of the cutoff.
    for u, v, n in (
        ((F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))),
        ((F(3, 5), F(0), F(4, 5)), (F(0), F(1), F(0)), (F(-4, 5), F(0), F(3, 5))),
    ):
        for (a, _, _), (bottom, top) in zip(LEVELS, bands, strict=True):
            sine, cosine = 2 * a / (1 + a * a), (1 - a * a) / (1 + a * a)
            pair = tuple(
                nearest(
                    tuple(
                        sine * (F(3, 5) * i + F(4, 5) * j) + sign * cosine * k
                        for i, j, k in zip(u, v, n, strict=True)
                    ),
                    mesh,
                )
                for sign in (1, -1)
            )
            heights = [
                radius * sum((i * j for i, j in zip(x, n, strict=True)), F(0))
                for x in pair
            ]
            for x in pair:
                require(
                    norm2(x) == 1
                    and all(
                        sum(i * j for i, j in zip(x, axis, strict=True)) > 0
                        for axis in (u, v)
                    ),
                    "grid point quarter",
                )
            require(
                heights[0] > 0 > heights[1]
                and all(bottom <= abs(h) <= top for h in heights),
                "grid point heights",
            )
            for cutoff, peeled in ((bottom / 2, True), ((1 + top) / 2, False)):
                require(
                    all((abs(h) > cutoff) == peeled for h in heights),
                    "cutoff spot check",
                )
            g, h = pair
            require(
                radius**2 * norm2(tuple(x - y for x, y in zip(g, h, strict=True)))
                >= bound * bound,
                "grid point lifted distance",
            )
    return bound


def lift_tip(p: Vector, b: Vector, t: F) -> Vector:
    return (*(x + t * (y - x) for x, y in zip(p, W, strict=True)), *(t * x for x in b))


def det(x: Vector, y: Vector, z: Vector) -> F:
    a, b, c = x
    d, e, f = y
    g, h, i = z
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def check_tip_pairs(transverses: tuple[Vector, ...], step: F, target: F) -> F:
    require(0 < step < min(F(1), 1 - target), "tip step in (0, min(1, 1-target))")
    contacts = tuple((*p, F(0), F(0), F(0)) for p in CONTACTS)
    tips: list[Vector] = []
    for b in transverses:
        require(norm2(b) <= F(1, 4), "point in first orbit disk")
        x, y = (lift_tip(p, b, step) for p in CONTACTS[:2])
        require(
            x[2:] == y[2:] and mixed_dist2(x, y) == (1 - step) ** 2,
            "tip pair lifted distance",
        )
        require(
            all(mixed_dist2(z, p) < 1 for z, p in product((x, y), contacts)),
            "no tip has a contact edge",
        )
        tips.extend((x, y))
    full = (*contacts, *tips)
    require(len(full) == len(set(full)), "distinct tip witness points")
    require(
        all(mixed_dist2(x, (F(0),) * 5) < F(1, 3) for x in tips),
        "only specified ball contacts",
    )
    distances = tuple(mixed_dist2(x, y) for x, y in combinations(full, 2))
    require(
        max(distances) == 1 and distances.count(F(1)) == 3,
        "only specified unit triangle",
    )
    return 1 - step


def check_tips(step: F, target: F) -> F:
    directions = tuple((F(1, 200), F(i, 200), F(i * i, 200)) for i in range(7))
    require(
        all(det(a, b, c) != 0 for a, b, c in combinations(directions, 3)),
        "no three directions coplanar",
    )
    transverses = tuple(tuple(k * x for x in d) for d, k in product(directions, (1, 2)))
    return check_tip_pairs(transverses, step, target)


def check_planar_tips(step: F, target: F) -> F:
    directions = tuple((F(1, 200), F(i, 200), F(0)) for i in range(3))
    require(
        all(u[0] * v[1] != u[1] * v[0] for u, v in combinations(directions, 2)),
        "three pairwise nonparallel planar directions",
    )
    return check_tip_pairs(directions, step, target)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=int, default=72)
    parser.add_argument("--target", type=F, default=F(99, 100))
    parser.add_argument("--tip-step", type=F, default=F(1, 200))
    args = parser.parse_args()
    mesh: int = args.mesh
    target: F = args.target
    step: F = args.tip_step
    require(target < 1, "target < 1")
    check_r105()
    pole = check_pole_net(mesh, target)
    tips = check_tips(step, target)
    planar = check_planar_tips(step, target)
    print(
        f"CERTIFIED: R105 admissible; pole net <= {3 + 2 * (2 * mesh + 1) ** 2} points; lifted distance >= {pole}."
    )
    print(f"CERTIFIED: 31 distinct admissible tip points; lifted distance >= {tips}.")
    print(
        f"CERTIFIED: 9 planar points, three nonparallel tip pairs at distance {planar}."
    )


if __name__ == "__main__":
    main()
