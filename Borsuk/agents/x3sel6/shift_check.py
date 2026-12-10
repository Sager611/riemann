"""Verify the upper-band directed shift and repeated-match cut."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import (
    R1,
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
    _slices,
)
from mixed_check import _cos

HI = Q(226000, 679999)
R_HIGH = Q(3313, 10000)
LOSS = Q(7, 200)
LIMIT = 180_000


def _floor(left: I, half_degrees: int) -> None:
    # (360-M)/2 = 180-M/2, cos M = -(1/(2r)-1).
    target = _cos(half_degrees)
    for r in _slices(left, HI):
        c = O / (TWO * r) - O
        cg, sg = Z - ((O - c) / TWO).sqrt(), ((O + c) / TWO).sqrt()
        c2 = r - L.sq()
        p = (O - TWO * r) / (TWO * (r * c2).sqrt())
        ce = cg * (O - TWO * p.sq()) + sg * (TWO * p * _sin(p))
        upper = (TWO * c2 * ce - T2 + TWO * r) / (TWO * L.sq())
        if upper.hi >= target.lo:
            msg = f"{half_degrees}/2° contact-gap angle did not separate"
            raise ValueError(msg)


def _individual(outer: tuple[I, I, I, I], floor: I) -> bool:
    # delta + psi_outer must reach G - psi_star. Both sums lie in [0,180].
    _, _, q, p = outer
    q, p = I(q.lo, q.lo), I(p.hi, p.hi)
    return (q * _sin(p) - p * _sin(q)).lo > floor.hi


def _outer92(r: I, b: I, d: I, c: I) -> tuple[I, I, I, I] | None:
    s = r - d
    aa = s - b.sq()
    lower = Q(29, 100).sq()
    if aa.hi < lower.lo or aa.lo > (r - L.sq()).hi:
        return None
    radius = r.sqrt()
    a = aa.clip(lower, r - L.sq()).sqrt()
    p = (O - r - s) / (TWO * radius * a)
    q = (T2 - s - r - TWO * LOSS * b * radius) / (TWO * a * c)
    p_max = Q(99, 100)
    if q.lo > O.hi or p.lo > p_max.hi:
        return None
    return s, a, q.clip(Z, O), p.clip(Z, p_max)


def _discard(box: tuple[I, ...], long_cos: I, *, wide: bool) -> bool:
    r, b, d, f, h = box
    if d.lo > h.hi:
        return True
    c = (r - L.sq()).sqrt()
    first, second = (
        _outer92(r, v, w, c) if wide else _outer(v, w, r, c, Z, T2)
        for v, w in ((b, d), (f, h))
    )
    if first is None or second is None:
        return True
    angles = _angles(r.lo)
    low_r = I(r.lo, r.lo)
    p = (O - TWO * low_r) / (TWO * (low_r * (low_r - L.sq())).sqrt())
    floor = angles[0] * _sin(p) + angles[1] * p
    if _individual(first, floor) or _individual(second, floor):
        return True
    s, a, _, _ = first
    t, z, _, _ = second
    cap = (O - s - t + TWO * b * f * long_cos) / (TWO * a * z)
    upper = _cap_upper(r, d, h, b, f, long_cos, cap.hi)
    return _separate(angles, first, second, upper)


def _cut(long_angle: int, *, wide: bool = False) -> int:
    long_cos = _cos(2 * long_angle)
    depth, slack = (Q(1, 2), Q(187, 1000)) if wide else (Q(49, 100), Q(7, 40))
    depth, slack = I(L.lo, depth.hi), I(0, slack.hi)
    left = R_HIGH if wide else R1
    stack = [(I(left.lo, HI.hi), depth, slack, depth, slack)]
    weights = (36, 3, 8, 3, 8)
    count = 0
    while stack:
        box = stack.pop()
        count += 1
        if count > LIMIT:
            msg = "box limit reached"
            raise ValueError(msg)
        if _discard(box, long_cos, wide=wide):
            continue
        i = max(range(len(box)), key=lambda k: weights[k] * (box[k].hi - box[k].lo))
        lo, hi = box[i].lo, box[i].hi
        if hi - lo <= S // (1 << 16):
            msg = f"undecided signed-deficit box {box}"
            raise ValueError(msg)
        mid = (lo + hi) // 2
        stack.extend(
            (
                (*box[:i], I(mid, hi), *box[i + 1 :]),
                (*box[:i], I(lo, mid), *box[i + 1 :]),
            ),
        )
    return count


def main() -> None:
    """Replay; weakening the long-angle floor must fail."""
    parser = ArgumentParser(description=__doc__)
    mutations = parser.add_mutually_exclusive_group()
    mutations.add_argument("--mutate", action="store_true")
    mutations.add_argument("--mutate-wide", action="store_true")
    args = parser.parse_args()
    _floor(R1, 169)
    angle = 90 if args.mutate else 150
    count = _cut(angle)
    stdout.write(f"84.5° angle floor; 90°/90°/{angle}° cut: {count} boxes\n")
    _floor(R_HIGH, 176)
    angle = 90 if args.mutate_wide else 148
    count = _cut(angle, wide=True)
    stdout.write(f"88° angle floor; 92°/92°/{angle}° cut: {count} boxes\n")


if __name__ == "__main__":
    main()
