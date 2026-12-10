"""Lower-band directional cap with joint transverse and planar depth."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import HALF, R0, R1, T2, TWO, I, L, O, Q, _slices, _small_angles
from mixed_check import _cos

NEAR_R = Q(161, 500)


def _turn(r: I, loss: I) -> None:
    root_r = r.sqrt()
    c = O / (TWO * r) - O
    lam = (O + TWO * c) * (HALF * (O - c)).sqrt()
    cap = (r - L.sq()).sqrt()
    w = cap / (root_r * lam)
    a = (O - TWO * r) / (TWO * root_r * lam)
    b = (r - a.sq()).sqrt()
    amin = (T2 - TWO * r * (O + loss)) / (TWO * cap)
    if w.hi >= O.lo or min(a.lo, amin.lo) <= Q(6, 25).hi:
        msg = "joint cap saturation or far depth bound"
        raise ValueError(msg)
    if (L * Q(6, 25) / cap).lo <= (loss * root_r).hi or (cap * b / a).lo <= (
        L * loss
    ).hi:
        msg = "joint cap maximizer not separated"
        raise ValueError(msg)
    if (TWO * r + (O - TWO * r) * w + TWO * L * b * loss).hi >= T2.lo:
        msg = "joint depth directional bound not separated"
        raise ValueError(msg)


def verify(*, mutate: bool = False) -> None:
    """Check all radius slabs and the near-edge facing cutoff."""
    loss = Q(1, 7) if mutate else Q(1, 8)
    if _cos(194).lo <= Q(-1, 8).hi:
        msg = "integer-degree directional cutoff not within range"
        raise ValueError(msg)
    for r in _slices(R0, R1):
        _turn(r, loss)
    _small_angles(NEAR_R, R1, HALF)
    if (O / (TWO * NEAR_R) - O + _cos(244)).lo <= (Q(8) * (O - T2)).hi:
        msg = "near-edge facing cutoff not separated"
        raise ValueError(msg)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    verify(mutate=parser.parse_args().mutate)
    stdout.write("256 radius slabs: 97-degree turn and 122-degree facing verified.\n")
