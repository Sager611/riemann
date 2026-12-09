"""Exact radius envelopes for a directed turn through a depth-limited neighbour."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import HALF, R0, R1, T2, TWO, I, L, O, Q, _slices
from mixed_check import _cos


def _upper(r: I, incoming_cos: I, outgoing_loss: I) -> I:
    c2 = r-L.sq()
    cap = (c2/r).sqrt()
    m = O/(TWO*r)-O
    wrap = (O+TWO*m)*(HALF*(O-m)).sqrt()
    k = HALF*(T2-TWO*r)
    u = c2+(L*incoming_cos).sq()
    depth = ((c2*(r*u-k.sq())).sqrt()-k*L*incoming_cos)/u
    w = cap/wrap
    if w.hi >= O.lo:
        msg = "cannot saturate target norm in this radius interval"
        raise ValueError(msg)
    return TWO*r+(O-TWO*r)*w+TWO*L*depth*outgoing_loss


def _run(*, mutate: bool) -> None:
    loss = Q(1, 5) if mutate else Q(2, 15)
    if _cos(192).lo <= Q(-2, 15).hi:
        msg = "96 degrees not in directional range"
        raise ValueError(msg)
    for r in _slices(R0, R1):
        if _upper(r, Q(0), loss).hi >= T2.lo:
            msg = "wrong-side bound not separated"
            raise ValueError(msg)
    stdout.write("Depth-limited 96° turn excluded on all 256 closed intervals.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    _run(mutate=parser.parse_args().mutate)
