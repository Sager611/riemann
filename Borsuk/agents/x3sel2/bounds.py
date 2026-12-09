"""Rational checks for the angular, variance and transport bounds in RR2."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from sys import stdout

from fans import require
from skew import CUT

T = Q(999, 1000)
PI_LO, PI_HI = Q(157, 50), Q(22, 7)
TAU = Q(1, 10_000)
B_MIN = Q(1, 4) - TAU
E_MAX = Q(12, 625)
R0 = Q(1, 3)


def low_sin(deg: int) -> Q:
    """Degrees to an exact sine lower bound on the used range."""
    return deg * PI_LO / 180 - (deg * PI_HI / 180) ** 3 / 6


def angular() -> None:
    """Check cap losses, angular steps and own-sector diameter."""
    require(CUT < T**2 / 3, "triangle-free band")
    require((1 - T**2 + 2 * (1 + T) * TAU) < E_MAX * B_MIN / 2, "anchor loss")
    require(2 * low_sin(6) ** 2 > E_MAX and low_sin(6) > 0, "global 12 degree step")
    require(2 * PI_LO / 180 * low_sin(34) > E_MAX, "refined 2 degree step")

    # sin(60.15 degrees)/(sqrt(3)/2) = cos(pi/1200)+sin(pi/1200)/sqrt(3).
    tlo, thi = PI_LO / 1200, PI_HI / 1200
    require(Q(7, 4) ** 2 > Q(3) and tlo - thi**3 / 6 > 0, "square root bracket")
    ratio = 1 - thi**2 / 2 + Q(4, 7) * (tlo - thi**3 / 6)
    require(ratio > (1 + 2 * TAU) / (T - 2 * TAU), "own-angle cap")


def twins(*, mutate: bool) -> None:
    """Check both distance bounds and monotonicity for B >= B_MIN."""
    require(2 * low_sin(55) > Q(8, 5), "110 degree separation")
    # sin75 = (sqrt(6)+sqrt(2))/4; 61/25 < sqrt(6), 7/5 < sqrt(2).
    require(Q(61, 25) ** 2 < Q(6) and Q(7, 5) ** 2 < Q(2), "150 degree brackets")
    require((Q(61, 25) + Q(7, 5)) / 2 > Q(19, 10), "150 degree separation")
    require(Q(7, 12) ** 2 > R0, "patch radius")
    max_delta = 3 - 3 * T**2
    for width, factor, delta in (
        (4, Q(8, 5), max_delta),
        (12 if not mutate else 40, Q(8, 5), Q(0)),
        (14, Q(19, 10), max_delta),
    ):
        lo = factor * B_MIN - 2 * TAU
        slope = 4 * Q(7, 12) * width * PI_HI / 180
        intercept = 4 * (delta + 2 * TAU * (2 + TAU))
        require(lo > 0, "positive separation")
        require(lo**2 > intercept + slope * B_MIN, "variance separation")
        require(2 * factor * lo > slope, "variance monotonicity")


def transport() -> None:
    """Check the two contact-cap transport regimes at their worst endpoints."""
    require(0 < Q(43, 50) ** 2 < Q(3, 4), "gap trig bracket")
    for r, delta, d, rho, cb in (
        (Q(329, 1000), Q(1, 40), Q(3, 200), Q(97, 100), Q(1, 2)),
        (Q(829, 2500), Q(1, 100), Q(3, 500), Q(1979, 2000), low_sin(10)),
    ):
        require(Q(57, 100) ** 2 < r < CUT, "radius bracket")
        gap_bound = -Q(1, 2) + delta**2 / 4 - Q(43, 50) * (delta - delta**3 / 6)
        require(gap_bound < 1 - 1 / (2 * r), "gap error")
        require(((R0 - r) / Q(57, 50)) ** 2 + R0 * delta**2 < d**2, "contact drift")
        loss = 1 - rho**2
        require((1 - rho) / 3 - (R0 - r) - rho**2 * d**2 / loss > 0, "transport cap")
        require(loss < cb / 8, "bearing exclusion")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="widen the lower cluster bound"
    )
    angular()
    twins(mutate=parser.parse_args().mutate)
    transport()
    stdout.write("Exact angular, variance and transport margins pass.\n")
