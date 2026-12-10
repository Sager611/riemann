"""Rational bounds for the coupled W-chord product in the two-cross cut."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from itertools import pairwise

from chain_check import R2, T2, TWO, I, L, O, Q, S

DEN = 10000
ACOS_END = 16000


def need(*, ok: bool, reason: str) -> None:
    """Fail closed under -O."""
    if not ok:
        raise ValueError(reason)


@lru_cache(maxsize=4096)
def cosine(k: int) -> I:
    """Cosine at k/DEN, via order-16 Taylor and an outward remainder."""
    need(ok=0 <= k <= ACOS_END, reason="acos grid range")
    x2 = Q(k, DEN).sq()
    term, result = O, O
    for i in range(1, 9):
        term = term * x2 / Q((2 * i - 1) * (2 * i))
        result = result + term if i % 2 == 0 else result - term
    tail = term * x2 / Q(17 * 18)
    return I(result.lo - tail.hi, result.hi)


def acos_bounds(x: I) -> I:
    """Enclose acos on [0,1] using the monotone certified cosine grid."""
    need(ok=0 <= x.lo <= x.hi <= S, reason="acos argument")
    lo, hi = 0, ACOS_END
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if cosine(mid).lo >= x.hi:
            lo = mid
        else:
            hi = mid
    left = lo
    lo, hi = 0, ACOS_END
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if cosine(mid).hi <= x.lo:
            hi = mid
        else:
            lo = mid
    return I(Q(left, DEN).lo, Q(hi, DEN).hi)


def slabs(lo: int, hi: int, n: int) -> tuple[I, ...]:
    """Exactly cover both closed endpoints."""
    return tuple(
        I(a, b) for a, b in pairwise(lo + (hi - lo) * i // n for i in range(n + 1))
    )


def verify(*, mutate: bool) -> None:
    """Check scalar angle bounds, then both extrema of the chord product."""
    pi = Q(355, 113)
    e = Q(2156, 1000)
    f = Q(241, 100)
    k = Q(1109, 1000)
    need(ok=k.sq().hi < Q(16, 13).lo, reason="R/C floor")
    need(
        ok=((O - T2) / (TWO * Q(49, 100) * Q(31, 100))).hi < Q(7, 1000).lo,
        reason="cosine loss",
    )
    need(
        ok=(pi - acos_bounds(Q(23, 25)) - acos_bounds(Q(5, 6))).hi < e.lo,
        reason="two cap angles",
    )
    for p in slabs(0, Q(23, 25).hi, 512):
        q = k * p - Q(7, 1000)
        if q.lo > S:
            continue
        d = acos_bounds(I(max(0, q.lo), max(0, q.lo)))
        need(
            ok=(d + pi - TWO * acos_bounds(I(p.hi, p.hi))).hi < f.lo,
            reason="one deficit plus twice a cap angle",
        )
    target = Q(1, 10) if mutate else Q(53, 500)
    r0 = Q(773, 2500)
    need(ok=(r0 - L.sq()).sqrt().lo > Q(49, 100).hi, reason="C floor")
    need(
        ok=(r0 * (O + Q(3) * Q(5, 6).sq())).lo > (O - L.sq()).hi,
        reason="W bound in the double cap",
    )
    for r in (r0, R2):
        two_cap = TWO * r + (O - TWO * r).sq() / (TWO * r * Q(5, 6).sq())
        need(ok=two_cap.hi < T2.lo, reason="both cap angles cannot be large")
    for r in slabs(r0.lo, R2.hi, 256):
        c2 = r - L.sq()
        c = c2.sqrt()
        amin = (T2 - TWO * r) / (TWO * c)
        d2 = (c - amin).sq()
        g = TWO * acos_bounds(O / (TWO * r) - O)
        delta = acos_bounds(amin / c)
        # Each angular spread also has an individual upper bound.
        cap = (
            pi
            - acos_bounds(Q(23, 25))
            - acos_bounds((O - TWO * r) / (TWO * r.sqrt() * c))
        )
        each_hi = max(0, (delta + cap - g).hi)
        angle_hi = min(2 * each_hi, max(0, (TWO * (f - g)).hi, (delta + e - g).hi))
        angle, each = Q(angle_hi, S), Q(min(each_hi, angle_hi), S)
        xy = each * (angle - each)
        endpoint = d2.sq() + d2 * c2 * (angle.sq() - TWO * xy) + (c2 * xy).sq()
        middle = d2 + c2 * angle.sq() / Q(4)
        need(
            ok=endpoint.hi < target.sq().lo and middle.hi < target.lo,
            reason=f"paired W-chord product ({r.lo}, {r.hi})",
        )
    need(
        ok=(Q(3).sqrt() / Q(16) - Q(53, 500)).lo > (O - T2).hi,
        reason="transverse margin",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    verify(mutate=parser.parse_args().mutate)
    print("Paired cut: 512 cap slabs, 256 radius slabs verified.")  # noqa: T201
