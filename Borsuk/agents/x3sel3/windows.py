"""Exact replay of the two matched-window rows and their signed boundary rule."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from sys import stdout

from chords import require


def _transport() -> None:
    # The reviewed equilateral orthogonal U2 is the sole imported geometry input.
    ts = Q(999, 1000) ** 2
    eps = 1 - ts
    tau = Q(1, 10000)
    require(
        (eps + 2 * (1 + Q(999, 1000)) * tau) < Q(12, 625) * 2 * (Q(1, 4) - tau) / 4,
        "fibre witness cosine error",
    )
    lo, top = Q(329, 1000), Q(1, 3)
    delta, drift, rho = Q(23, 1000), Q(7, 500), Q(39, 40)
    cos_hi = -Q(1, 2) + delta**2 / 4 - Q(433, 500) * (delta - delta**3 / 6)
    require(Q(433, 500) ** 2 < Q(3, 4), "sqrt3/2 lower bound")
    require(cos_hi < 1 - 1 / (2 * lo), "contact gap error")
    require(Q(57, 100) ** 2 < lo, "square root radius floor")
    require(((top - lo) / Q(57, 50)) ** 2 + top * delta**2 < drift**2, "contact drift")
    require(
        (1 - rho) / 3 - (top - lo) - rho**2 * drift**2 / (1 - rho**2) > 0,
        "transport caps",
    )
    angle_lo = 24 * Q(314, 100) / 180
    angle_hi = 24 * Q(22, 7) / 180
    require((angle_lo - angle_hi**3 / 6) / 8 > 1 - rho**2, "66-degree correction")
    stdout.write("Lower transport: strictly greater than 66 degrees\n")


def _unfibred() -> None:
    cos_floor = Q(143, 200)
    cos_cap = Q(23, 100)
    pi_hi = Q(22, 7)
    require(1 - (Q(431, 1800) * pi_hi) ** 2 / 2 > cos_floor, "cos(43.1 degrees)")
    require(Q(131, 1800) * pi_hi < cos_cap, "cos(76.9 degrees)")
    require(Q(1, 3) < Q(7, 12) ** 2, "max b norm")
    gain = (cos_floor / 4 - Q(7, 12) * cos_cap) / 2
    require(gain > 1 - Q(999, 1000) ** 2 + Q(1, 50), "non-fibre score threshold")


def _windows(*, mutate: bool) -> None:
    a, half = Q(311, 10), 60
    for beta, q, bad in ((66, 26, Q(0)), (83, 10 if mutate else 12, Q(5, 2))):
        phi = half + a + q
        extent = half + a - beta
        require(0 < extent < q < half, "each boundary has a disjoint q-window")
        require(q - extent > bad, "pure start window")
        require((phi - 90) * Q(22, 7) / 180 + Q(12, 625) < Q(1, 2), "h > 60 degrees")
        e = beta - q - 180, a - 120
        excluded = -120 - q, -120 + q
        worst = max(abs(x - y) for x in e for y in excluded)
        require(worst < half, "preceding window excluded")
        stdout.write(f"beta={beta}, q={q}; one-boundary window {q - extent} degrees\n")


def _boundary_masks() -> None:
    # Encode an upper conflict by s=1 and a lower conflict by s=-1.
    types = tuple((j, s) for j in range(3) for s in (-1, 1))
    feasible, max_hit = 0, 2
    for k in range(len(types) + 1):
        for case in combinations(types, k):
            hit = {j for j, _ in case}
            if any((j + s) % 3 in hit for j, s in case):
                continue
            feasible += 1
            require(len(hit) <= max_hit, "three boundaries cannot be hit")
            if len(hit) == max_hit:
                require(
                    len({(j - int(s == 1)) % 3 for j, s in case}) == 1,
                    "one sector absorbs both boundaries",
                )
    stdout.write(f"All {feasible} signed boundary masks covered\n")


type Edge = tuple[int, int]


def _abstract_extends(edges: frozenset[Edge], *, deleted: int = -1) -> bool:
    # In each owner the bearing gaps are exactly 120°, so no shared sector.
    owners = tuple(
        tuple(v for v in group if v != deleted)
        for group in ((0, 1, 2), (3, 4, 5), (6, 7))
    )
    options = tuple(permutations((i, 3, 4), len(vs)) for i, vs in enumerate(owners))
    vertices = tuple(v for vs in owners for v in vs)
    for parts in product(*options):
        flat = tuple(col for part in parts for col in part)
        colours = dict(zip(vertices, flat, strict=True))
        if all(deleted in e or colours[e[0]] != colours[e[1]] for e in edges):
            return True
    return False


def _abstract() -> None:
    star = {(2, j) for j in (3, 4, 5)}
    fork = {(i, j) for i in (0, 1) for j in (6, 7)}
    edges = frozenset(star | fork)
    require(not _abstract_extends(edges), "eight-ray abstract failure")
    require(
        all(_abstract_extends(edges - {e}) for e in edges),
        "abstract edge minimality",
    )
    require(
        all(_abstract_extends(edges, deleted=v) for v in range(8)),
        "abstract vertex minimality",
    )
    stdout.write("Eight-ray abstract failure: all single deletions repair\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="shorten upper window")
    _transport()
    _windows(mutate=parser.parse_args().mutate)
    _boundary_masks()
    _unfibred()
    _abstract()
