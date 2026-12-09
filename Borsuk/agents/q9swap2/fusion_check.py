"""Exact constants and occupied-band attachment for the partial fusion theorem."""

# ruff: noqa: INP001, T201

from fractions import Fraction as Q
from itertools import combinations
from sys import argv
from typing import NamedTuple

from gate_hull import BASE, B, C, Point, dist_cmp, require, sites

GAP = Q(999, 1000)
DELTA = Q(1, 10**12)
T2 = 1 - DELTA
CAP_LO, CAP_HI = Q(748, 1000), Q(749, 1000)
H_MAX, B_MIN = Q(49, 200), Q(47, 100)


class Ids(NamedTuple):
    """Two complementary four-sites, one opposite four-site, three two-sites."""

    major: tuple[Point, Point]
    opposite: Point
    pairs: tuple[Point, Point, Point]


def demand() -> Ids:
    """Reconstruct the unscaled six demand sites."""

    def four(high: str, s: Q) -> Point:
        return Point(tuple(Q(3 if str(j) in high else -1, 8) for j in BASE), (s, Q(0)))

    def two(high: str) -> Point:
        return Point(tuple(Q(int(str(j) in high), 2) for j in BASE), (Q(-1, 2), Q(0)))

    return Ids(
        (four("0246", Q(1, 4)), four("1357", Q(1, 4))),
        four("0145", Q(-1, 4)),
        (two("03"), two("12"), two("45")),
    )


def contract(p: Point, a: Q) -> Point:
    """Contract the site about the common origin without moving the anchors."""
    centre = Q(1, len(BASE))
    return Point(
        tuple(centre + a * (x - centre) for x in p.mu),
        (a * p.height[0], a * p.height[1]),
    )


def check_constants() -> None:
    """Replay rational inequalities used in both localization and colouring."""
    sq = (
        Q(3, 4) + (H_MAX + Q(1, 4)) ** 2,
        Q(7, 16) + (H_MAX + Q(1, 2)) ** 2,
        Q(1, 12) + Q(1, 4) + Q(1, 6) + Q(1, 4),
        Q(1, 12) + Q(3, 16) + Q(1, 4) + Q(1, 4),
        Q(518, 1000) ** 2 + CAP_HI**2,
    )
    require(max(sq) < GAP, "colour separation bound missing")
    require(
        CAP_LO + B_MIN > 1
        and CAP_LO + Q(1, 2) > 1
        and (CAP_LO + Q(1, 4)) ** 2 + Q(1, 4) > 1,
        "literal fusion height bound fails",
    )
    cut = Q(9, 10)
    wing = Q(54, 100)
    require(
        CAP_LO + cut / 2 > 1
        and (CAP_LO + cut / 4) ** 2 + Q(432, 1000) ** 2 > 1
        and wing > (1 - CAP_LO) / B_MIN
        and wing**2 / 12 + Q(1, 4) + wing / 6 + (wing / 2 + Q(1, 4)) ** 2 < GAP,
        "cap-major exception bound fails",
    )
    middle = Q(3, 5)
    require(
        (Q(1, 6) + Q(77, 100)) ** 2 < Q(99, 100)
        and Q(1, 2) + 33 * DELTA < middle < CAP_LO - 33 * DELTA
        and Q(33, 2) * (CAP_LO - Q(1, 2)) ** 2 > 1,
        "tiny site or cap localization bound fails",
    )
    sep = Q(1, 2000)
    radius = 9 * 10**6 * DELTA
    require(
        Q(1, 4) * (Q(1, 4) - H_MAX) - H_MAX / 1000 > sep
        and Q(1, 50) < C / 16
        and 2 * radius < C / 4
        and (1 - 133 * DELTA) * (radius - 133 * DELTA) * sep**2 > 2 * DELTA
        and (1 - radius) ** 2 * (1 - GAP) > DELTA
        and (1 - radius) * (1 - 33 * DELTA) * (1 - GAP) > DELTA,
        "dominant site bound fails",
    )
    upper = Q(79, 100)

    def gate_contact(d: Q) -> Q:
        return Q(1, 4) + C * C / 2 + (B + C / 4) * d + Q(7, 16) * d * d

    require(
        gate_contact(Q(3, 4)) < 1 < gate_contact(upper)
        and (1 + upper) ** 2 / 4 + (H_MAX + upper / 4) ** 2 < 1
        and Q(1, 4) + Q(3, 16) * upper**2 + upper / 4 + (H_MAX + upper / 2) ** 2 < 1
        and Q(1, 12) + upper**2 / 4 + upper / 6 + (Q(1, 2) + upper / 4) ** 2 < 1,
        "no-cap exact-contact example bounds fail",
    )


def cap_sample(*, mutate: bool) -> None:
    """Check every distance in the 35-site residual fusion and replay its repair."""
    t = Q(189, 1000)
    d = 4 * t / (1 + t * t)
    if mutate:
        d += Q(1, 1000)
    h = (1 - t - t * t) / (1 + t * t)
    require(CAP_LO < h < CAP_HI, "not in occupied band")
    anchors = tuple(z.x for z in sites() if z.kind == "anchor")
    gates = tuple(contract(z.x, Q(1, 4)) for z in sites() if z.kind != "anchor")
    seed = demand()
    demand_sites = tuple(
        contract(z, d) for z in (*seed.major, seed.opposite, *seed.pairs)
    )
    cap = Point((Q(1, len(BASE)),) * len(BASE), (-h, Q(0)))
    points = (*anchors, *gates, *demand_sites, cap)
    major0 = len(anchors) + len(gates)
    cap_id = len(points) - 1
    expected = {*combinations(BASE, 2), (major0, cap_id), (major0 + 1, cap_id)}
    require(
        min(points[major0].mu) < -Q(1, 32) and -points[major0].height[0] < Q(1, 4),
        "sample is not residual",
    )
    far = set[tuple[int, int]]()
    for (i, x), (j, y) in combinations(enumerate(points), 2):
        require(dist_cmp(x, y, Q(0)) > 0, "duplicate support points")
        require(dist_cmp(x, y, Q(1)) <= 0, f"incompatible sites {i}, {j}")
        if dist_cmp(x, y, T2) > 0:
            require(dist_cmp(x, y, Q(1)) == 0, "expected exact contact")
            far.add((i, j))
    require(far == expected, "wrong cap attachment graph")
    labels = [p.label for p in points]
    active = {v for i, j in far if labels[i] == labels[j] for v in (i, j)}
    require(active == {major0, cap_id}, "wrong monochromatic contacts")
    deleted = {
        v: {
            labels[w]
            for i, j in far
            for z, w in ((i, j), (j, i))
            if z == v and w not in active
        }
        for v in active
    }
    require(deleted == {major0: set(), cap_id: {1}}, "wrong actual deletions")
    labels[cap_id] = len(BASE)
    require(
        all(labels[i] != labels[j] for i, j in far),
        "frozen repair does not extend",
    )
    print(
        f"{len(points)} sites, {len(far)} unit edges; "
        "occupied-band frozen repair passes",
    )


def main() -> None:
    """Run the exact certificate or its incompatible-contraction mutation."""
    require(argv[1:] in ([], ["--mutate"]), "unknown argument")
    check_constants()
    cap_sample(mutate=bool(argv[1:]))


if __name__ == "__main__":
    main()
