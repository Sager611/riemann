"""Coupled contact-gap and four-point bounds for a co-bearing competitor."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from sys import stdout

from chain_check import HALF, R0, SQRT3HALF, T2, TWO, I, L, O, Z, _sin, _slices
from gap_caps import verify
from middle_check import DEEP, _boxes
from mixed_check import _cos
from strong_turn_check import NEAR_R
from turn_check import _add

type Trig = tuple[I, I]
MODERATE = 180  # units of half a degree


@lru_cache(maxsize=360)
def _cs(half_degrees: int) -> Trig:
    c = _cos(half_degrees)
    return c, _sin(c)


def _cap(r: I, angle: int) -> Trig | None:
    """Cosine and sine of an upper gap (angle given in half-degree units)."""
    cm = (O - O / (TWO * r)).lo
    if angle <= MODERATE:
        c2 = r - L.sq()
        psi = (O - TWO * r) / (TWO * (r * c2).sqrt())
        q = (T2 - TWO * r + TWO * L.sq() * _cs(angle)[0]) / (TWO * c2)
        if q.lo > O.hi:
            return None
        if q.lo <= HALF.hi or psi.hi >= SQRT3HALF.lo:
            msg = "angular branch in gap cap"
            raise ValueError(msg)
        ps = (_sin(psi), psi)
        q = q.clip(Z, O)
        cm = max(cm, _add(_add(ps, ps), (q, _sin(q)))[0].lo)
    c = I(cm, cm)
    if not _cos(264).hi < c.lo < HALF.lo:
        msg = "gap cap outside (60,132) degrees"
        raise ValueError(msg)
    return c, _sin(c)


def _gap_floor(v: int, floor: int | None) -> None:
    """If v_actual >= v, bound AB+BC, or rule out all three far edges."""
    # AB angle w = 120-d lies in [60,105]; BC angle = 240-v_actual-w <=97.
    for r in _slices(R0, NEAR_R):
        ca = _cap(r, 120) if floor is None else _cs(2 * floor)
        if ca is None:
            continue
        caps = {a: _cap(r, a) for a in range(2 * (240 - v) - 210, 211)}
        for low in range(120, 210):
            b = caps[low + 1]
            c = caps[min(194, 2 * (240 - v) - low)]
            if b is None or c is None:
                continue
            if _add(_add(ca, b), c)[1].hi >= 0:
                msg = f"gap floor not separated: {v=} {floor=} {low=} {r=}"
                raise ValueError(msg)


def _co_bearing(*, mutate: bool) -> None:
    # (inclusive v lower, inclusive v upper, integer g_AC floor, maximum u ruled out).
    cases = (
        (75, 77, 108, 45),
        (77, 79, 109, 48),
        (79, 81, 110, 51),
        (81, 83, 111, 53),
        (83, 85, 112, 55),
        (85, 86, 113, 57),
    )
    verify(tuple((u, g) for _, _, g, u in cases))
    _gap_floor(86, None)
    for i, (lower, upper, gap, u) in enumerate(cases):
        _gap_floor(lower, gap + int(mutate and i == 0))
        cosines = (_cos(2 * (120 - u)), _cos(2 * upper), _cos(2 * (240 - upper)))
        boxes = _boxes(cosines, DEEP, gap)
        stdout.write(f"Co-bearing v in [{lower},{upper}]: {boxes} boxes.\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    _co_bearing(mutate=p.parse_args().mutate)
