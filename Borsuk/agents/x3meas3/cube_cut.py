"""Replay the 90°/90°/150° signed-deficit cut down to 163/500."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import (
    T2,
    TWO,
    I,
    L,
    O,
    Q,
    S,
    _angles,
    _cap_upper,
    _outer,
    _separate,
    _sin,
)
from mixed_check import _cos
from shift_check import HI, _discard, _individual

BOX_LIMIT = 180_000


def _tightened(box: tuple[I, ...], match: I, long_cos: I) -> bool:
    """89°/89° pilot. The main certificate reuses the reviewed 90° test unchanged."""
    r, b, d, f, h = box
    if d.lo > h.hi:
        return True
    c = (r - L.sq()).sqrt()
    first, second = _outer(b, d, r, c, match, T2), _outer(f, h, r, c, match, T2)
    if first is None or second is None:
        return True
    angles = _angles(r.lo)
    u = I(r.lo, r.lo)
    p = (O - TWO * u) / (TWO * (u * (u - L.sq())).sqrt())
    floor = angles[0] * _sin(p) + angles[1] * p
    if _individual(first, floor) or _individual(second, floor):
        return True
    s, a, _, _ = first
    t, z, _, _ = second
    cap = (O - s - t + TWO * b * f * long_cos) / (TWO * a * z)
    upper = _cap_upper(r, d, h, b, f, long_cos, cap.hi)
    return _separate(angles, first, second, upper)


def check_cut(angle: int, left: I, *, tighten: bool) -> int:
    """Return the closed node count, or reject the first unresolved box."""
    long_cos, match = _cos(2 * angle), _cos(178)
    depth, slack = I(L.lo, Q(49, 100).hi), I(0, Q(7, 40).hi)
    stack = [(I(left.lo, HI.hi), depth, slack, depth, slack)]
    weights = (36, 3, 8, 3, 8)
    count = 0
    while stack:
        box = stack.pop()
        count += 1
        if count > BOX_LIMIT:
            msg = "box limit reached"
            raise ValueError(msg)
        rejected = (
            _tightened(box, match, long_cos)
            if tighten
            else _discard(box, long_cos, wide=False)
        )
        if rejected:
            continue
        j = max(range(len(box)), key=lambda k: weights[k] * (box[k].hi - box[k].lo))
        lo, hi = box[j].lo, box[j].hi
        if hi - lo <= S // (1 << 23):
            intervals = [(x.lo / S, x.hi / S) for x in box]
            msg = f"unresolved intervals (display only): {intervals}"
            raise ValueError(msg)
        mid = (lo + hi) // 2
        children = (I(mid, hi), I(lo, mid))
        stack.extend((*box[:j], child, *box[j + 1 :]) for child in children)
    return count


def main() -> None:
    """Replay normal and weakened long-angle bounds."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--lower", choices=("full", "angle-floor"))
    parser.add_argument("--tighten", action="store_true")
    args = parser.parse_args()
    endpoints = {"full": Q(773, 2500), "angle-floor": Q(161, 500), None: Q(163, 500)}
    left = endpoints[args.lower]
    match = 89 if args.tighten else 90
    angle = 90 if args.mutate else 151 if args.tighten else 150
    count = check_cut(angle, left, tighten=args.tighten)
    stdout.write(f"{match}/{match}/{angle}: {count} closed nodes\n")


if __name__ == "__main__":
    main()
