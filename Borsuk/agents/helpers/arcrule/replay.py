"""Exact classification of the arcrcover witness, also under python -O."""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import isqrt
from pathlib import Path

sys.dont_write_bytecode = True
src = Path(__file__).resolve().parent.parent / "arcrcover"
sys.path.insert(0, str(src))
from check import I, Point, Q, Witness, d2, trig

Edge = tuple[int, int]
G, T = F(".30"), F(".9999")
ZERO = I.from_q(0)


def need(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(f"Certificate failed: {message}")


def sqrt_bounds(sq: I) -> str:
    unit = 10**12
    a, b = [isqrt(x*unit**2//Q) for x in (sq.lo, sq.hi)]
    return f"[{a//unit}.{a%unit:012d}, {(b+1)//unit}.{(b+1)%unit:012d}]"


def decimal(x: F) -> str:
    # These inputs are written as terminating decimals of at most 14 places.
    scaled = x * 10**14
    need(scaled.denominator == 1, "decimal output precision")
    n = scaled.numerator
    return f"{n//10**14}.{n%10**14:014d}".rstrip("0").rstrip(".")


def sector_caps(long: list[Edge], h: list[F], t: list[F], w: F) -> None:
    # Pair lies in a lifted closed sector iff its residue is in [lo, hi].
    intervals: list[list[tuple[F, F, F]]] = [[], [], []]
    events = {F(0), F(120)}
    for i, j in long:
        if i < 3:
            continue
        for a, b in product((t[i], t[i]+360), (t[j], t[j]+360)):
            for k, entries in enumerate(intervals):
                lo, hi = max(a, b)-w-120*k, min(a, b)-120*k
                if lo <= hi and hi >= 0 and lo < 120:
                    entries.append((lo, hi, min(h[i], h[j])))
                    events.update(z for z in (lo, hi) if 0 < z < 120)
    ordered = sorted(events)
    samples = ordered[:-1]+[(a+b)/2 for a, b in pairwise(ordered)]
    rows = [(s, [max((v for a, b, v in es if a <= s <= b), default=F(0))
                 for es in intervals]) for s in samples]
    for label, results in (
        ("fixed sectors 0,1", [(min(c[0], c[1]), s) for s, c in rows]),
        ("any two sectors", [(sorted(c)[1], s) for s, c in rows]),
    ):
        cap, residue = min(results)
        need(cap >= G, "baseline sector obstruction")
        print(f"R closed windows, {label}: cap {decimal(cap)} at residue {decimal(residue)}")


def main() -> None:
    row: Witness = json.loads((src / "witness.json").read_text(), parse_float=F)
    r, sites = row["r"], row["sites"]
    w = row["width"]
    need((r, row["g"], w, row["mode"], len(sites)) ==
         (F(".322"), G, F("120.04"), "buffered", 48), "input metadata")
    c = 1-F(1, 2)/r
    need(-1 < c < 0 and 4*r*(1-c*c) < 1 and 2*r*(1-c) == 1, "contacts")
    rad, s = I.from_q(r).sqrt(), I.from_q(1-c*c).sqrt()
    contacts: list[Point] = [
        (rad, ZERO, ZERO, ZERO), (rad*I.from_q(c), rad*s, ZERO, ZERO),
        (rad*I.from_q(2*c*c-1), rad*s*I.from_q(2*c), ZERO, ZERO),
    ]
    pts = contacts.copy()
    owners = list(range(3))
    heights = [F(0)]*3
    bearings = [F(0)]*3
    for x, y, h, t in sites:
        need(0 <= t < 360 and h >= G and x*x+y*y+h*h <= r, "site constraints")
        a, b, height = I.from_q(x), I.from_q(y), I.from_q(h)
        pts.append((a, b, height*trig(t, 0), height*trig(t, 1)))
        scores = [a*p[0]+b*p[1] for p in contacts]
        owner = max(range(3), key=lambda k: scores[k].lo)
        need(all(scores[owner].lo > z.hi for k, z in enumerate(scores) if k != owner),
             "strict nearest owner")
        owners.append(owner)
        heights.append(h)
        bearings.append(t)

    sq = {(i, j): d2(pts[i], pts[j]) for i, j in combinations(range(len(pts)), 2)}
    need(all(d.hi <= Q for (_, j), d in sq.items() if j >= 3), "diameter")
    bound = T*T*Q
    need(all(d.lo > bound or d.hi < bound for d in sq.values()), "long-edge signs")
    long = [e for e, d in sq.items() if d.lo > bound]
    common = [(min(heights[i], heights[j]), i, j) for i, j in long if owners[i] == owners[j]]
    print(f"Sites owned by p0,p1,p2: {[owners[3:].count(k) for k in range(3)]}")
    print(f"Long edges: {len(long)}; common-owner: {len(common)}")
    for k in range(3):
        edges = sorted((h, i, j) for h, i, j in common if owners[i] == k)
        if edges:
            h, i, j = edges[0]
            print(f"p{k}: minimum incident height {decimal(h)}, edge ({i-3},{j-3}), "
                  f"endpoint heights {decimal(heights[i])}, {decimal(heights[j])}")
        else:
            print(f"p{k}: no same-owner long edge")
    need(not common or min(common)[0] >= G, "long edge has ineligible endpoint")

    mid, end = 119, 200
    need(0 < mid < 180 and 0 < end-mid < 180, "free arc widths")
    colors = [k if h < G or t >= end else (3 if t < mid else 4)
              for k, h, t in zip(owners, heights, bearings, strict=True)]
    within = {e: d for e, d in sq.items() if colors[e[0]] == colors[e[1]]}
    i, j = max(within, key=lambda e: within[e].hi)
    need(within[i, j].hi < bound, "within-colour distances")
    print(f"C: [0,{mid}), [{mid},{end}) mod 360")
    print(f"Color counts (p0,p1,p2,arc1,arc2): {[colors.count(k) for k in range(5)]}")
    print(f"Max within color: {sqrt_bounds(I(max(d.lo for d in within.values()), within[i,j].hi))}"
          f"; largest upper bound at witness sites ({i-3},{j-3})")
    sector_caps(long, heights, bearings, w)


if __name__ == "__main__":
    main()
