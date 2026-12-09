"""Exact scalar slack for the wave-4 circle and four-cone examples."""
# ruff: noqa: INP001

from fractions import Fraction as Q
from sys import argv, stdout


def _require(ok: bool, label: str) -> None:  # noqa: FBT001 -- test expressions.
    if not ok:
        raise ValueError(label)


def _circle() -> None:
    axial_max_sq = Q(3, 40) ** 2 / Q(3, 8)
    beta_min_sq = Q(1, 8) - axial_max_sq
    _require(axial_max_sq == Q(3, 200), "axis bound")
    _require(beta_min_sq == Q(11, 100) and 3 * beta_min_sq > Q(1, 4), "ring height")


def _curve(z: Q) -> None:
    contact_sq = Q(3, 8)
    half_sq = Q(1, 4)
    c = Q(1, 3)
    nmin, nmax = c**2 + half_sq - c * z, c**2 + half_sq + c * z
    _require(nmin > Q(5, 32)**2, "curve height")
    w = Q(1, 100)
    _require(nmax + w**2 < contact_sq, "curve norm")
    ub_r = Q(5, 8)
    _require(ub_r**2 > contact_sq and nmax + (ub_r + w) ** 2 < 1, "contacts")
    a2, cone, b = Q(8, 9), Q(8, 9), Q(4, 3)
    _require(cone > b * z and Q(2, 3) < (cone - b * z) ** 2, "small p")
    _require(a2 * (1 - z**2) < (cone + b * z) ** 2, "strict cone at p=1")
    rt = Q(99, 100)
    _require(rt**2 < 1 - z**2 and Q(9, 10) ** 2 < a2 < 1, "sqrt bounds")
    _require(Q(9, 10) * rt - 9 * z**2 / rt - 9 * b * z > 0, "derivative")


def _four_cones() -> None:
    _require(Q(1, 2) < Q(3, 4)**2, "a-d bound")
    _require(Q(3, 8) < Q(5, 8)**2 and Q(1, 8)**2 < Q(1, 8), "b-d bound")
    _require(Q(1, 4) + 2 * Q(3, 8) == 1, "d unit norm")
    _require(2 * Q(1, 4) + Q(1, 2) == 1, "a,b unit norms")


if __name__ == "__main__":
    _circle()
    _curve(Q(1, 26) if "--mutate" in argv else Q(1, 25))
    _four_cones()
    stdout.write("Wave-4 exact scalar checks passed\n")
