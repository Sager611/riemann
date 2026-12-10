"""Exact chord bound for two wide bearing groups in each of three owners."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import pairwise
from sys import stdout

from chain_check import HALF, R0, R1, SQRT3HALF, T2, TWO, I, L, O, Q, _sin, _slices
from turn_check import _chord_cos


def main(*, mutate: bool) -> None:
    """Bound the W chord and subtract it from the transverse chord."""
    parts = 32
    cuts = tuple(
        HALF.lo + (Q(4, 5).hi - HALF.lo) * i // parts for i in range(parts + 1)
    )
    boxes = 0
    for r in _slices(R0, R1):
        c2 = r - L.sq()
        c = c2.sqrt()
        for lo, hi in pairwise(cuts):
            cu = I(lo, hi)
            cv = SQRT3HALF * _sin(cu) - HALF * cu
            h0, h1 = TWO * L.sq() * cu, TWO * L.sq() * cv
            spread = _chord_cos(r, h0, h1)
            if spread is None:
                continue
            a_min = (T2 - TWO * r + h1) / (TWO * c)
            w2 = (c - a_min).sq() + TWO * c2 * (O - I(spread, spread))
            cross = Q(-1) if mutate else O
            transverse = L.sq() * (cu + cv + cross)
            if (transverse - w2).lo <= (O - T2).hi:
                msg = f"unseparated box {r}, {cu}"
                raise ValueError(msg)
            boxes += 1
    stdout.write(f"Wide-group chord verified: {boxes} surviving radius/cosine boxes.\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    main(mutate=p.parse_args().mutate)
