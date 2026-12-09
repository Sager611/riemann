"""Test wide-candidate middle edges without a near edge."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import pairwise
from sys import stdout

from chain_check import (
    HALF,
    R0,
    R1,
    SQRT3HALF,
    T2,
    TWO,
    I,
    L,
    O,
    Q,
    Z,
    _sin,
    _slices,
    _sweep,
)
from mixed_check import _cos
from turn_check import _add


def _gaps(*, mutate: bool) -> None:
    parts = 48
    lo, hi = _cos(90).lo, _cos(74).hi
    cuts = tuple(lo+(hi-lo)*j//parts for j in range(parts+1))
    if _cos(194).lo <= Q(-2, 15).hi:
        msg = "weighted turn cannot be used at 97 degrees"
        raise ValueError(msg)
    extras = (28, 28) if mutate else (23, 25)
    cos_sin = tuple((_cos(2*d), _cos(180-2*d)) for d in extras)
    for r in _slices(R0, R1):
        c2 = r-L.sq()
        p = (O-TWO*r)/(TWO*(r*c2).sqrt())
        if p.lo <= HALF.hi or p.hi >= SQRT3HALF.lo:
            msg = "psi star outside (30,60)"
            raise ValueError(msg)
        dp = _add((_sin(p), p), (_sin(p), p))
        six = _add(_add(dp, dp), dp)
        for a, b in pairwise(cuts):
            cd = I(a, b)
            sd = _sin(cd)
            cm = SQRT3HALF*sd-HALF*cd
            base = (cm, *(cd*c-sd*s for c,s in cos_sin))
            qs = tuple((T2-TWO*r+TWO*L.sq()*v)/(TWO*c2) for v in base)
            if max(q.lo for q in qs) > O.hi:
                continue
            if min(q.lo for q in qs) <= HALF.hi:
                msg = "bearing deficit outside [0,60)"
                raise ValueError(msg)
            bound = six
            for q in qs:
                cos_deficit = q.clip(Z, O)
                bound = _add(bound, (cos_deficit, _sin(cos_deficit)))
            if bound[1].hi >= 0:
                msg = "three upper contact gaps do not sum to <360 degrees"
                raise ValueError(msg)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    _gaps(mutate=parser.parse_args().mutate)
    boxes = _sweep(T2, 240_000, HALF.sqrt(), require_near=False)
    stdout.write(f"Three-gap and two-middle exclusions: {boxes} chain boxes.\n")
