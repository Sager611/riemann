"""Outward checks for the padded quarter selector."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import product
from sys import stdout

from chain_check import (
    HALF,
    R0,
    R1,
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
    _small_angles,
)
from mixed_check import _cos

LIMIT = 40000


def matched(theta: int) -> int:
    """Exclude two moderate matches and one long crossed pair."""
    mc, lc = _cos(2 * theta), _cos(2 * (240 - theta))
    depth, slack = I(L.lo, Q(483, 1000).hi), I(0, Q(171, 1000).hi)
    stack = [(I(R0.lo, R1.hi), depth, slack, depth, slack)]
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
        a1, a2 = _outer(b, d, r, c, mc, T2), _outer(f, h, r, c, mc, T2)
        if a1 is None or a2 is None:
            continue
        s, a, _, _ = a1
        t, z, _, _ = a2
        cross = (O - s - t + TWO * b * f * lc) / (TWO * a * z)
        if _separate(_angles(r.lo), a1, a2, _cap_upper(r, d, h, b, f, lc, cross.hi)):
            continue
        if max(x.hi - x.lo for x in box) <= S // (1 << 17):
            msg = f"unseparated dyadic box: {box}"
            raise ValueError(msg)
        k = max(range(len(box)), key=lambda i: weights[i] * (box[i].hi - box[i].lo))
        lo, hi = box[k].lo, box[k].hi
        mid = (lo + hi) // 2
        if not lo < mid < hi:
            msg = "stagnant split"
            raise ValueError(msg)
        stack.extend(
            (
                (*box[:k], I(mid, hi), *box[k + 1 :]),
                (*box[:k], I(lo, mid), *box[k + 1 :]),
            ),
        )
    return checked


def aligned() -> None:
    """Extend the reviewed 60° aligned obstruction to 119.5° own separations."""
    rt, x = Q(3).sqrt(), Q(22, 7 * 720)
    sn, cs = Q(4319, 5000), Q(63, 125)
    if (HALF * rt * (O - HALF * x.sq()) - HALF * x).lo <= sn.hi or (
        HALF + HALF * rt * x
    ).hi >= cs.lo:
        msg = "quarter-degree trigonometric enclosure"
        raise ValueError(msg)
    high = Q(39, 100)
    kinds = ((TWO * L * sn, Q(0)), ((L + high) * sn, (high - L) * cs))
    bound = Q(10043, 125000) + O - T2
    for (p, q), (u, v) in product(kinds, repeat=2):
        if (p - rt * q).lo <= 0 or (u - rt * v).lo <= 0:
            msg = "chord component monotonicity"
            raise ValueError(msg)
        if (HALF * (p * u - q * v) - HALF * rt * (p * v + q * u)).lo <= bound.hi:
            msg = "119.5° aligned chord bound"
            raise ValueError(msg)


def main() -> None:
    """Run the exact bounds or deliberately widen the matched-angle input."""
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    n = matched(85 if p.parse_args().mutate else 72)
    aligned()
    _small_angles(R1, Q(226000, 679999), _cos(152))
    stdout.write(f"Matched chord: {n} boxes; 119.5° aligned and upper >76° verified.\n")


if __name__ == "__main__":
    main()
