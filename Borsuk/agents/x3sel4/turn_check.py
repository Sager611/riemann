"""Exact radius envelopes for a directed turn through a depth-limited neighbour."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import HALF, R0, R1, T2, TWO, I, L, O, Q, _angles, _sin, _slices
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


def _add(a: tuple[I, I], b: tuple[I, I]) -> tuple[I, I]:
    c, s = a
    d, t = b
    return c*d-s*t, c*t+s*d


def _chords(r: I) -> None:
    root_r, c2 = r.sqrt(), r-L.sq()
    c = c2.sqrt()
    pstar = (O-TWO*r)/(TWO*root_r*c)
    cg, sg, _, _, _ = _angles(r.lo)

    def endpoints(h: I) -> tuple[tuple[I, I], tuple[I, I]]:
        q = (T2-TWO*r+h)/(TWO*c2)
        astar = (T2-TWO*L.sq()+h).sqrt()-c
        p = c/root_r-(h-(O-T2))/(TWO*root_r*astar)
        return (q, _sin(q)), (_sin(p), p)

    d0, p0 = endpoints(Q(1, 16))
    d1, p1 = endpoints(Q(1, 80))
    base = _add((_sin(pstar), pstar), (cg, Q(0)-sg))
    for delta, psi in ((d0, p1), (d1, p0)):
        if _add(base, _add(delta, psi))[0].lo <= _cos(72).hi:
            msg = "W chord bound not separated at 36 degrees"
            raise ValueError(msg)


def _run(*, mutate: bool) -> None:
    loss = Q(1, 5) if mutate else Q(2, 15)
    if _cos(192).lo <= Q(-2, 15).hi:
        msg = "96 degrees not in directional range"
        raise ValueError(msg)
    if _cos(168).lo <= Q(1, 10).hi or _cos(72).lo <= Q(4, 5).hi or _cos(48).lo <= Q(9, 10).hi:
        msg = "trigonometric chord constants not separated"
        raise ValueError(msg)
    for r in _slices(R0, R1):
        if _upper(r, Q(0), loss).hi >= T2.lo:
            msg = "wrong-side bound not separated"
            raise ValueError(msg)
        _chords(r)
    w2 = Q(207, 1000).sq()+TWO*(R1-L.sq())*Q(1, 5)
    if (Q(27, 160)-w2).lo <= (O-T2).hi:
        msg = "chord dot-product gap not separated"
        raise ValueError(msg)
    stdout.write("256 exact intervals: depth-limited turn and signed chord verified.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    _run(mutate=parser.parse_args().mutate)
