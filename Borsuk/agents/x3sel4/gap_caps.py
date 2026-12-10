"""Uniform closed-radius contact-gap ceilings from the reviewed saturation bound."""

# ruff: noqa: INP001
from functools import lru_cache
from itertools import pairwise

from chain_check import HALF, R0, R1, SQRT3HALF, T2, TWO, I, L, O, Q, Z, _sin, _slices
from mixed_check import _cos
from turn_check import _add

CAPS = (
    (40, 107),
    (45, 108),
    (50, 110),
    (55, 112),
    (60, 114),
    (65, 117),
    (70, 120),
    (75, 122),
    (80, 125),
    (85, 127),
    (90, 130),
)
FALLBACK = 132
ALL = 180
SLABS = _slices(R0, R1)


def verify(caps: tuple[tuple[int, int], ...] = CAPS, fallback: int = FALLBACK) -> None:
    """Verify g < cap given a far edge at an angle at most the associated cutoff."""
    trig = tuple((a, g, _cos(2 * a), _cos(2 * g)) for a, g in caps)
    cos_fb = _cos(2 * fallback).hi
    for r in SLABS:
        c = O / (TWO * r) - O
        if (Z - c).lo <= cos_fb:
            msg = "fallback contact gap not separated"
            raise ValueError(msg)
        c2 = r - L.sq()
        p = (O - TWO * r) / (TWO * (r * c2).sqrt())
        if p.hi >= SQRT3HALF.lo:
            msg = "psi angle branch"
            raise ValueError(msg)
        psi = (_sin(p), p)
        ps2 = _add(psi, psi)
        for a, g, cos_a, cos_g in trig:
            if (Z - c).lo > cos_g.hi:
                continue
            q = (T2 - TWO * r + TWO * L.sq() * cos_a) / (TWO * c2)
            if q.lo > O.hi:
                continue
            if q.lo <= Q(1, 2).hi:
                msg = "deficit angle branch"
                raise ValueError(msg)
            q = q.clip(Z, O)
            if _add(ps2, (q, _sin(q)))[0].lo <= cos_g.hi:
                msg = f"gap cap not verified: {a=} {g=}"
                raise ValueError(msg)


@lru_cache(maxsize=128)
def _trig(a: int) -> I:
    return _cos(2 * a)


@lru_cache(maxsize=17_000)
def _cap(index: int, a: int) -> tuple[I, I] | None:
    r = SLABS[index]
    cm = (O - O / (TWO * r)).lo
    if a != ALL:
        c2 = r - L.sq()
        p = (O - TWO * r) / (TWO * (r * c2).sqrt())
        q = (T2 - TWO * r + TWO * L.sq() * _trig(a)) / (TWO * c2)
        if q.lo > O.hi:
            return None
        if p.hi >= SQRT3HALF.lo or q.lo <= Q(1, 2).hi:
            msg = "joint saturation branch"
            raise ValueError(msg)
        q = q.clip(Z, O)
        psi = (_sin(p), p)
        cv = _add(_add(psi, psi), (q, _sin(q)))[0].lo
        cm = max(cm, cv)
    # These checks put the artificial upper angle in (60,180).
    if not -O.lo < cm < Q(1, 2).lo:
        msg = "joint upper gap angle outside (60,180)"
        raise ValueError(msg)
    cos_gap = I(cm, cm)
    return cos_gap, _sin(cos_gap)


def excludes(angles: tuple[int, ...]) -> bool:
    """Certify three selected edge cutoffs on a common radius range."""
    for i in range(len(SLABS)):
        a, b, c = (_cap(i, j) for j in angles)
        if a is None or b is None or c is None:
            continue
        if _add(_add(a, b), c)[1].hi >= 0:
            return False
    return True


def verify_window() -> None:
    """Exclude edge-angle cutoffs (60,120-d,30+d), d in [30,60]."""
    parts = 64
    lo, hi = HALF.lo, SQRT3HALF.hi
    cuts = tuple(lo + (hi - lo) * j // parts for j in range(parts + 1))
    for r in SLABS:
        c2 = r - L.sq()
        p = (O - TWO * r) / (TWO * (r * c2).sqrt())
        if not HALF.hi < p.lo <= p.hi < SQRT3HALF.lo:
            msg = "window psi branch"
            raise ValueError(msg)
        psi = (_sin(p), p)
        ps2 = _add(psi, psi)
        ps6 = _add(_add(ps2, ps2), ps2)
        for low, high in pairwise(cuts):
            cd = I(low, high)
            sd = _sin(cd)
            cs = (HALF, SQRT3HALF * sd - HALF * cd, SQRT3HALF * cd - HALF * sd)
            qs = tuple((T2 - TWO * r + TWO * L.sq() * v) / (TWO * c2) for v in cs)
            if any(q.lo > O.hi for q in qs):
                continue
            bound = ps6
            for q in qs:
                if q.lo <= HALF.hi:
                    msg = "window deficit branch"
                    raise ValueError(msg)
                x = q.clip(Z, O)
                bound = _add(bound, (x, _sin(x)))
            if bound[1].hi >= 0:
                msg = "near plus two moderate gap window not separated"
                raise ValueError(msg)
