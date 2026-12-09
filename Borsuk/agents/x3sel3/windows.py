"""Exact replay of the two matched-window rows and their signed boundary rule."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from sys import stdout

from chords import require


def transport() -> None:
    # The reviewed equilateral orthogonal U2 is the sole imported geometry input.
    ts = Q(999, 1000)**2
    eps = 1-ts
    tau = Q(1, 10000)
    require((eps + 2*(1 + Q(999, 1000))*tau) < Q(12, 625)*2*(Q(1, 4)-tau)/4,
            "fibre witness cosine error")
    lo, top = Q(329, 1000), Q(1, 3)
    delta, drift, rho = Q(23, 1000), Q(7, 500), Q(39, 40)
    cos_hi = -Q(1, 2) + delta**2/4 - Q(433, 500)*(delta-delta**3/6)
    require(Q(433, 500)**2 < Q(3, 4), "sqrt3/2 lower bound")
    require(cos_hi < 1-1/(2*lo), "contact gap error")
    require(Q(57, 100)**2 < lo, "square root radius floor")
    require(((top-lo)/Q(57, 50))**2 + top*delta**2 < drift**2, "contact drift")
    require((1-rho)/3 - (top-lo) - rho**2*drift**2/(1-rho**2) > 0, "transport caps")
    angle_lo = 24*Q(314, 100)/180
    angle_hi = 24*Q(22, 7)/180
    require((angle_lo-angle_hi**3/6)/8 > 1-rho**2, "orthogonal correction at 66 degrees")
    stdout.write("Lower transport: strictly greater than 66 degrees\n")


def windows(*, mutate: bool) -> None:
    a = Q(311, 10)
    for beta, q, bad in ((66, 26, Q(0)), (83, 10 if mutate else 12, Q(5, 2))):
        phi = 60+a+q
        extent = 60+a-beta
        require(0 < extent < q < 60, "each boundary has a disjoint q-window")
        require(q-extent > bad, "pure start window")
        require((phi-90)*Q(22, 7)/180 + Q(12, 625) < Q(1, 2), "h > 60 degrees")
        e = beta-q-180, a-120
        excluded = -120-q, -120+q
        require(max(abs(x-y) for x in e for y in excluded) < 60, "preceding window excluded")
        stdout.write(f"beta={beta}, q={q}; one-boundary window {q-extent} degrees\n")


def boundary_masks() -> None:
    # Encode an upper conflict by s=1 and a lower conflict by s=-1.
    types = tuple((j, s) for j in range(3) for s in (-1, 1))
    feasible = 0
    for k in range(7):
        for case in combinations(types, k):
            hit = {j for j, _ in case}
            if any((j+s) % 3 in hit for j, s in case):
                continue
            feasible += 1
            require(len(hit) <= 2, "three boundaries cannot be hit")
            if len(hit) == 2:
                require(len({(j-int(s == 1)) % 3 for j, s in case}) == 1,
                        "one sector absorbs both boundaries")
    stdout.write(f"All {feasible} signed boundary masks covered\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="shorten the upper rotation window")
    transport()
    windows(mutate=parser.parse_args().mutate)
    boundary_masks()
