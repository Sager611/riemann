#!/usr/bin/env python3
"""Exact bounds and the four-branch core of the nonpin loan fixture."""

# /// script
# dependencies = ["numpy"]
# ///
from fractions import Fraction as F
from itertools import product
from sys import argv

from unions import require, roll_scores

type Profile = tuple[F, F, F, F]


def g(h: F) -> F:
    return F(5, 4) - 4 * h + 5 * h * h


def dot(x: Profile, y: Profile) -> F:
    return sum((a * b for a, b in zip(x, y, strict=True)), F(0))


def main() -> None:
    c_x = (F(0), F(9, 16), F(0), F(7, 16))
    u = F(9, 20) if "--mutate" in argv else F(4, 9)
    c_y = (F(1, 64), u, 1 - u - F(1, 64), F(0))
    require(dot(c_x, c_y) == F(1, 4), "borrower edge is not unit")
    require(F(5, 4) - dot(c_x, c_x) == F(95, 128), "pin norm formula")
    z = F(1, 22)
    w_lo, w_hi = F(17, 20), F(851, 1000)
    require(
        (2 * w_lo - 1) ** 2 < F(178, 363) < (2 * w_hi - 1) ** 2, "hub radical bounds"
    )
    require((1 + F(178, 363)) / 2 + F(1, 3) == g(z), "hub norm formula")

    def a(h: F, w: F) -> F:
        return 3 * (F(1, 4) + h * z - w / 64)

    def residual(h: F, w: F) -> F:
        q = a(h, w)
        return q * q + (1 - q) ** 2 + dot(c_y, c_y) - g(h)

    lo, hi = F(1, 24), F(1, 22)
    require(F(7, 10) < a(lo, w_hi) < a(hi, w_lo) < F(3, 4), "borrower strict contact")
    require(
        residual(lo, w_lo) < 0 < residual(hi, w_hi), "borrower deficit does not bracket"
    )
    require(F(1, 3) > F(1, 4) and F(1, 8) > F(5, 32) ** 2, "nonedge and height slacks")

    for aligned in (False, True):
        s = roll_scores(aligned=aligned)
        profiles = (c_x, c_y, *((w, F(0), F(0), 1 - w) for w in (w_lo, w_hi)))
        for p, j in zip(profiles, (1, 2 if aligned else 1, 0, 0), strict=True):
            v = tuple(
                sum((q * r for q, r in zip(p, col, strict=True)), F(0))
                for col in zip(*s, strict=True)
            )
            require(
                all(v[j] > r for k, r in enumerate(v) if k != j),
                "unexpected cone on lift",
            )

    # Four branch copies q0:0, x, y, z:2. Different colours at the three edges.
    lists = ((0,), (0, 5), (2, 5), (2,))
    edges = ((0, 1), (1, 2), (2, 3))
    for skip in (None, *range(4)):
        sat = any(
            all(skip in (i, j) or a[i] != a[j] for i, j in edges)
            for a in product(*lists)
        )
        require(sat == (skip is not None), f"not a minimal branch path: skip={skip}")
    print("exact: nonpin loan blocks q0 roll; branch deletions and alignment repair")


if __name__ == "__main__":
    main()
