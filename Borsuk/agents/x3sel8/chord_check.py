"""Signed-deficit cuts for two matched far pairs and one long cross."""

from argparse import ArgumentParser

from chain_check import I, L, O, Q, S, T2, TWO, _angles, _cap_upper, _outer, _separate
from mixed_check import _cos


def verify(first: int, second: int, angle: int) -> int:
    """Verify both signs of the signed W-deficit on full closed scalar boxes."""
    depth = I(L.lo, Q(49, 100).hi)
    slack = I(0, Q(7, 40).hi)
    start = I(Q(161, 500).lo, Q(226000, 679999).hi)
    stack = [(start, depth, slack, depth, slack)]
    weights = (36, 3, 8, 3, 8)
    mc, nc, lc = (_cos(2 * a) for a in (first, second, angle))
    checked = 0
    while stack:
        box = stack.pop()
        checked += 1
        if checked > 125_000:
            msg = "unverified: box budget"
            raise ValueError(msg)
        r, b, d, f, h = box
        if first == second and d.lo > h.hi:
            continue
        c = (r - L.sq()).sqrt()
        a1, a2 = _outer(b,d,r,c,mc,T2), _outer(f,h,r,c,nc,T2)
        if a1 is None or a2 is None:
            continue
        s, a, _, _ = a1
        t, z, _, _ = a2
        cross = (O - s - t + TWO*b*f*lc) / (TWO*a*z)
        if _separate(_angles(r.lo),a1,a2,_cap_upper(r,d,h,b,f,lc,cross.hi)):
            continue
        k = max(range(5), key=lambda i: weights[i] * (box[i].hi - box[i].lo))
        lo, hi = box[k].lo, box[k].hi
        if hi - lo <= S // (1 << 16):
            msg = f"unverified: {box}"
            raise ValueError(msg)
        mid = (lo + hi) // 2
        stack.extend(((*box[:k], I(lo, mid), *box[k+1:]), (*box[:k], I(mid, hi), *box[k+1:])))
    return checked


def main() -> None:
    """Replay closed boxes; a weakened cross floor must reject."""
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    p.add_argument("ceilings", nargs="*", type=int)
    args = p.parse_args()
    a,b,c = args.ceilings or (80,80,155)
    c = 90 if args.mutate else c
    print(f"{a}/{b}/{c}: {verify(a,b,c)} closed boxes")


if __name__ == "__main__":
    main()
