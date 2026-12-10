"""Closed radius checks for angular conflict cuts."""

from argparse import ArgumentParser

from chain_check import I, L, O, Q, T2, TWO, Z, _sin, _slices
from mixed_check import _cos
from turn_check import _add, _chord_cos

LEFT = Q(161, 500)
RIGHT = Q(226000, 679999)


def check(first: int, second: int, cross0: int, cross1: int) -> None:
    """Two matched far pairs force the transverse/W chord bounds to disagree."""
    c0, c1, c2, c3 = (_cos(2 * d) for d in (first, second, cross0, cross1))
    h0, h1 = TWO * L.sq() * c0, TWO * L.sq() * c1
    trans = L.sq() * (c0 + c1 - c2 - c3)
    for r in _slices(LEFT, RIGHT):
        s = _chord_cos(r, h0, h1)
        if s is None:
            continue
        a = (r - L.sq()).sqrt()
        h = I(min(h0.lo,h1.lo),min(h0.hi,h1.hi))
        low = (T2 - TWO * r + h) / (TWO * a)
        w2 = (a - low).sq() + TWO * (r - L.sq()) * (O - I(s,s))
        if (trans - w2).lo <= (O - T2).hi:
            msg = f"undecided chord {first}/{second}/{cross0}/{cross1} {r}"
            raise ValueError(msg)
    print(f"chord {first}/{second}/{cross0}/{cross1}: OK")


def gap_cut(first: int, second: int, left: I = LEFT) -> None:
    """Exclude two distinct owner pairs with the given far-bearing ceilings."""
    for r in _slices(left, RIGHT):
        c = (r - L.sq()).sqrt()
        p = (O - TWO * r) / (TWO * r.sqrt() * c)
        q = (T2 - TWO * r + L.sq() * (_cos(2*first) + _cos(2*second))) / (TWO * c.sq())
        if q.lo > O.hi:
            continue
        q = q.clip(Z,O)
        # H=(360-M)/2. Calculate cos(H-2 psi_*).
        m = O / (TWO * r) - O
        co = Z - ((O - m) / TWO).sqrt()
        si = ((O + m) / TWO).sqrt()
        test = _add((co,si),(O-TWO*p.sq(), Z-TWO*p*_sin(p)))[0]
        if q.lo <= test.hi:
            msg = f"undecided contact-gap cut through {first}/{second}: {r}"
            raise ValueError(msg)
    print(f"distinct owner pairs through {first}/{second}: OK")


def main() -> None:
    """Check the selected ordered chord and common-radius gap cuts."""
    p = ArgumentParser(description=__doc__)
    flags = p.add_mutually_exclusive_group()
    flags.add_argument("--mutate", action="store_true")
    flags.add_argument("--pilot", action="store_true")
    a = p.parse_args()
    if a.pilot:
        for row in ((75,65,100,110),(65,72,105,105),(75,80,90,120),(71,76,90,124),(70,80,105,105),(72,80,105,120),(73,85,110,140)):
            try:
                check(*row)
            except ValueError as exc:
                print(exc)
        for first,second in ((62,89),(64,87),(68,83),(71,80),(73,78),(74,77),(76,75)):
            try:
                gap_cut(first,second)
            except ValueError as exc:
                print(exc)
        for first,second in ((78,89),(80,87),(82,86),(84,84),(76,90),(84,85),(87,80)):
            try:
                gap_cut(first,second,Q(329,1000))
            except ValueError as exc:
                print(exc)
    else:
        check(75, 75, 105 if a.mutate else 120, 105 if a.mutate else 120)
        gap_cut(75,75)



if __name__ == "__main__":
    main()
