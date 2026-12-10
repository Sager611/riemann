"""Outward verifier for two matched edges and one long crossed pair."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import R0, R1, S, T2, TWO, I, L, O, Q, _angles, _cap_upper, _outer, _separate
from middle_check import _lower_angles
from mixed_check import _cos

LIMIT = 40000


def certify(theta: int, lower: I, higher: I, *, gap: int | None = None) -> int:
    """Certify two matches <= theta and a crossed angle >= 240-theta."""
    mc, lc = _cos(2 * theta), _cos(2 * (240 - theta))
    floor = None if gap is None else (_cos(2*gap), _cos(180-2*gap))
    depth, slack = I(L.lo, Q(483, 1000).hi), I(0, Q(171, 1000).hi)
    stack = [(I(lower.lo, higher.hi), depth, slack, depth, slack)]
    weights = (28, 4, 8, 4, 8)
    checked = 0
    while stack:
        box = stack.pop()
        checked += 1
        if checked > LIMIT:
            msg = f"undecided after {LIMIT} boxes"
            raise ValueError(msg)
        r, b, d, f, h = box
        if d.lo > h.hi:
            continue  # symmetry of the two outer scalar pairs
        c = (r - L.sq()).sqrt()
        a1 = _outer(b, d, r, c, mc, T2)
        a2 = _outer(f, h, r, c, mc, T2)
        if a1 is None or a2 is None:
            continue
        s, a, _, _ = a1
        t, z, _, _ = a2
        cross = (O - s - t + TWO * b * f * lc) / (TWO * a * z)
        angles = _angles(r.lo) if floor is None else _lower_angles(r.lo, floor)
        if _separate(angles, a1, a2, _cap_upper(r, d, h, b, f, lc, cross.hi)):
            continue
        if max(x.hi - x.lo for x in box) <= S // (1 << 17):
            msg = f"unseparated small box: {tuple((x.lo / S, x.hi / S) for x in box)}"
            raise ValueError(msg)
        k = max(range(len(box)), key=lambda i: weights[i]*(box[i].hi - box[i].lo))
        lo, hi = box[k].lo, box[k].hi
        mid = (lo + hi) // 2
        if not lo < mid < hi:
            msg = "stagnant split"
            raise ValueError(msg)
        stack.extend(((*box[:k], I(mid, hi), *box[k+1:]), (*box[:k], I(lo, mid), *box[k+1:])))
    return checked


def main() -> None:
    """Run the fixed proof or weaken the angle for a negative control."""
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    p.add_argument("--theta", type=int, default=72)
    p.add_argument("--gap-sum", action="store_true")
    p.add_argument("--lower", type=int, default=3042, help="lower radius in ten-thousandths")
    args = p.parse_args()
    if args.gap_sum:
        # M at the band bottom is < 131°; compare cosines on [0,180].
        if (O-O/(TWO*R0)).lo <= _cos(262).hi:
            raise ValueError("fallback contact gap 131° not separated")
        boxes = 0
        for k in range(61, 91):
            g = k+38 if not args.mutate else k+10
            boxes += certify(k, R0, R1, gap=g)
        stdout.write(f"Gap cap phi+39° certified: {boxes} boxes in 30 angle cells.\n")
        return
    theta = 85 if args.mutate else args.theta
    lo = R0 if args.lower == 3042 else Q(args.lower, 10000)
    if not (60 <= theta <= 90 and R0.lo <= lo.lo < R1.lo):
        p.error("require angle in [60,90] and lower radius in [0.3042,0.329)")
    n = certify(theta, lo, R1)
    stdout.write(f"Certified {theta=} from {args.lower}/10000 to 329/1000: {n} boxes.\n")


if __name__ == "__main__":
    main()
