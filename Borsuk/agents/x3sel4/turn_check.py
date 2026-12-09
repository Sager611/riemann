"""Exact radius envelopes for a directed turn through a depth-limited neighbour."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import pairwise, product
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
    S,
    Z,
    _angles,
    _sin,
    _slices,
)
from mixed_check import _cos


def _upper(r: I, outgoing_loss: I) -> I:
    c2 = r-L.sq()
    cap = (c2/r).sqrt()
    m = O/(TWO*r)-O
    wrap = (O+TWO*m)*(HALF*(O-m)).sqrt()
    depth = (r-(HALF*(T2-TWO*r)).sq()/c2).sqrt()
    w = cap/wrap
    if w.hi >= O.lo:
        msg = "cannot saturate target norm in this radius interval"
        raise ValueError(msg)
    return TWO*r+(O-TWO*r)*w+TWO*L*depth*outgoing_loss


def _add(a: tuple[I, I], b: tuple[I, I]) -> tuple[I, I]:
    c, s = a
    d, t = b
    return c*d-s*t, c*t+s*d


def _chord_cos(r: I, h0: I, h1: I) -> int | None:
    root_r, c2 = r.sqrt(), r-L.sq()
    c = c2.sqrt()
    pstar = (O-TWO*r)/(TWO*root_r*c)
    cg, sg, ce, _, _ = _angles(r.lo)

    def endpoints(h: I) -> tuple[tuple[I, I], tuple[I, I]] | None:
        q = (T2-TWO*r+h)/(TWO*c2)
        if q.lo > min(S, ce.hi):
            return None
        q = q.clip(Z, O)
        astar = (T2-TWO*L.sq()+h).sqrt()-c
        p = c/root_r-(h-(O-T2))/(TWO*root_r*astar)
        if p.lo < Z.lo or p.hi > S:
            msg = "invalid arcsine bound"
            raise ValueError(msg)
        return (q, _sin(q)), (_sin(p), p)

    e0, e1 = endpoints(h0), endpoints(h1)
    if e0 is None or e1 is None:
        return None
    d0, p0 = e0
    d1, p1 = e1
    base = _add((_sin(pstar), pstar), (cg, Z-sg))
    return min(_add(base, _add(d, p))[0].lo for d, p in ((d0, p1), (d1, p0)))


def _same_signed(r: I, cu: I) -> None:
    plus = SQRT3HALF*_sin(cu)
    cm, cross = HALF*cu+plus, plus-HALF*cu
    h0, h1 = TWO*L.sq()*cu, TWO*L.sq()*cross
    spread = _chord_cos(r, h0, h1)
    if spread is None:
        return
    c2 = r-L.sq()
    a_min = (T2-TWO*r+h1)/(TWO*c2.sqrt())
    w2 = (c2.sqrt()-a_min).sq()+TWO*c2*(O-I(spread, spread))
    for a, b in product((L, Q(39, 100)), (L, Q(483, 1000))):
        chord = L*a*cu+(L-a)*b*cross+L.sq()*cm
        if (chord-w2).lo <= (O-T2).hi:
            msg = "same-signed W/Π gap did not separate"
            raise ValueError(msg)


def _run(*, mutate: bool) -> None:
    loss = Q(1, 5) if mutate else Q(2, 15)
    if _cos(192).lo <= Q(-2, 15).hi:
        msg = "96 degrees not in directional range"
        raise ValueError(msg)
    trig_checks = ((168, Q(1, 10)), (72, Q(4, 5)), (48, Q(9, 10)))
    if any(_cos(a).lo <= q.hi for a, q in trig_checks):
        msg = "trigonometric chord constants not separated"
        raise ValueError(msg)
    parts = 32
    lo, hi = HALF.lo, Q(4, 5).hi
    cuts = tuple(lo+(hi-lo)*j//parts for j in range(parts+1))
    for r in _slices(R0, R1):
        if _upper(r, loss).hi >= T2.lo:
            msg = "wrong-side bound not separated"
            raise ValueError(msg)
        spread = _chord_cos(r, Q(1, 16), Q(1, 80))
        if spread is not None and spread <= _cos(72).hi:
            msg = "W chord bound not separated at 36 degrees"
            raise ValueError(msg)
        for lo, hi in pairwise(cuts):
            _same_signed(r, I(lo, hi))
    w2 = Q(207, 1000).sq()+TWO*(R1-L.sq())*Q(1, 5)
    if (Q(27, 160)-w2).lo <= (O-T2).hi:
        msg = "chord dot-product gap not separated"
        raise ValueError(msg)
    stdout.write("Turns and both wide chords verified: 256 radius / 32 cosine cells.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    _run(mutate=parser.parse_args().mutate)
