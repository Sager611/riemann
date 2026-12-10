"""Four-point signed-deficit cap for a long off-diagonal."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import (
    HALF,
    R0,
    T2,
    TWO,
    I,
    L,
    O,
    Q,
    S,
    Z,
    _angles,
    _cap_upper,
    _outer,
    _separate,
    _sin,
)
from gap_caps import verify, verify_window
from mixed_check import _cos
from strong_turn_check import NEAR_R

BOX_LIMIT = 80_000
DEEP = Q(483, 1000)


def _lower_angles(endpoint: int, floor: tuple[I, I] | None) -> tuple[I, I, I, I, I]:
    angles = _angles(endpoint)
    if floor is None or floor[0].hi >= angles[0].lo:
        return angles
    g, sg = floor
    cp = angles[4]
    sp = _sin(cp)
    return g, sg, g * cp + sg * sp, sg * cp - g * sp, cp


def _boxes(
    cosines: tuple[I, I, I],
    first_depth: I,
    gap: int | None = None,
) -> int:
    c0, c1, cl = cosines
    floor = None if gap is None else (_cos(2 * gap), _cos(180 - 2 * gap))
    slack = I(0, Q(171, 1000).hi)
    stack = [
        (I(R0.lo, NEAR_R.hi), I(L.lo, first_depth.hi), slack, I(L.lo, DEEP.hi), slack),
    ]
    weights = (23, 4, 7, 4, 7)
    boxes = 0
    while stack:
        box = stack.pop()
        boxes += 1
        if boxes > BOX_LIMIT:
            msg = "middle cap box limit"
            raise ValueError(msg)
        r, b, d, f, h = box
        c = (r - L.sq()).sqrt()
        first = _outer(b, d, r, c, c0, T2)
        second = _outer(f, h, r, c, c1, T2)
        if first is None or second is None:
            continue
        s, a, _, _ = first
        t, z, _, _ = second
        cap = (O - s - t + TWO * b * f * cl) / (TWO * a * z)
        upper = _cap_upper(r, d, h, b, f, cl, cap.hi)
        if _separate(_lower_angles(r.lo, floor), first, second, upper):
            continue
        i = max(range(len(box)), key=lambda k: weights[k] * (box[k].hi - box[k].lo))
        lo, hi = box[i].lo, box[i].hi
        m = (lo + hi) // 2
        if m in (lo, hi):
            msg = f"middle cap undecided on {tuple((v.lo / S, v.hi / S) for v in box)}"
            raise ValueError(msg)
        stack.extend(
            ((*box[:i], I(m, hi), *box[i + 1 :]), (*box[:i], I(lo, m), *box[i + 1 :])),
        )
    return boxes


def _moderate() -> None:
    verify(((55, 112), (64, 117), (68, 119)), 131)
    verify_window()
    for u, v, g in ((75, 75, None), (79, 79, 110), (65, 83, 112)):
        cs = (_cos(2 * u), _cos(2 * v), _cos(2 * (240 - v)))
        boxes = _boxes(cs, DEEP, g)
        stdout.write(f"Moderate {u}/{v}, W gap floor {g}: {boxes} boxes.\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--two-moderate", action="store_true")
    mode.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    if args.two_moderate:
        _moderate()
    elif args.mutate:
        c = _cos(168)
        _boxes((c, c, _cos(312)), DEEP)
    else:
        n = _boxes((HALF, Z, _cos(300)), Q(39, 100))
        stdout.write(f"Near-to-moderate with long off-diagonal: {n} boxes.\n")
