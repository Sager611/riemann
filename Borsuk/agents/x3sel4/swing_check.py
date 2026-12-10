"""Exact turn-size bounds from two incident far edges at different vertices."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from sys import stdout

from chain_check import AMIN, PMAX, R0, T2, TWO, I, L, O, Q, S, Z, _sin
from mixed_check import _cos
from strong_turn_check import NEAR_R
from turn_check import _add

type Cut = tuple[int, int, int]
type Box = tuple[I, I, I]
MODERATE, LONG = 90, 150
BOX_LIMIT = 12_000


def _exclude(box: Box, cosines: Box) -> bool:
    cb, ca, cg = cosines
    r, b, d = box
    s = r - d
    c = (r - L.sq()).sqrt()
    a2 = s - b.sq()
    if a2.hi < AMIN.sq().lo:
        return True
    a = a2.clip(AMIN.sq(), r - L.sq()).sqrt()
    if (r + s + TWO * c * a - TWO * b * L * ca).hi < T2.lo:
        return True
    k = (O - r - s) / (TWO * r.sqrt())
    ptarget = k / a
    if ptarget.lo > PMAX.hi:
        return True
    ptarget = ptarget.clip(Z, PMAX)
    q = (T2 - TWO * r + TWO * L.sq() * cb) / (TWO * c.sq())
    if q.lo > S:
        return True
    p = (O - TWO * r) / (TWO * r.sqrt() * c)
    p, q = I(p.hi, p.hi), I(q.lo, q.lo)
    st, ct = _add((_sin(p), p), (q, _sin(q)))
    if st.lo <= 0:
        return False
    w = k * ct - a * _sin(ptarget) * st
    loss = Z - b * cg
    w = I(max(0, w.hi), max(0, w.hi))
    loss = I(max(0, loss.hi), max(0, loss.hi))
    if (loss * c).hi <= (w * L).lo:
        chord = c * w + L * loss
    else:
        chord = (r * (w.sq() + loss.sq())).sqrt()
    return (r + s + TWO * chord).hi < T2.lo


@lru_cache(maxsize=256)
def verifies(cut: Cut) -> int:
    """Exclude (source to other owner, target's incident far, source to target)."""
    beta, alpha, gamma = cut
    if not (0 <= beta <= MODERATE and 0 <= alpha <= MODERATE <= gamma <= LONG):
        msg = "angle cutoff outside swing proof"
        raise ValueError(msg)
    cosines = _cos(2 * beta), _cos(2 * alpha), _cos(2 * gamma)
    slack = I(0, Q(171, 1000).hi)
    stack: list[Box] = [(I(R0.lo, NEAR_R.hi), I(L.lo, Q(483, 1000).hi), slack)]
    n = 0
    while stack:
        box = stack.pop()
        n += 1
        if n > BOX_LIMIT:
            return 0
        if _exclude(box, cosines):
            continue
        weight = (17, 4, 8)
        j = max(range(3), key=lambda i: weight[i] * (box[i].hi - box[i].lo))
        lo, hi = box[j].lo, box[j].hi
        mid = (lo + hi) // 2
        if mid in (lo, hi):
            return 0
        for new in (I(mid, hi), I(lo, mid)):
            u, v, w = (new if i == j else a for i, a in enumerate(box))
            stack.append((u, v, w))
    return n


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("angle", nargs=3, type=int)
    args = parser.parse_args()
    b, a, g = args.angle
    stdout.write(f"{(b, a, g)}: {verifies((b, a, g))} boxes (0 means undecided)\n")
