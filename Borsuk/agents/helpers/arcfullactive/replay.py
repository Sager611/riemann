"""Outward-rounded replay of diameter, active gates and the full angle cover."""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path
from typing import TypedDict

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "arcrcheck"))
from check import U, add, enc, extreme, mul, need, neg, ray, scale  # noqa: E402

I = tuple[int, int]
V = tuple[I, I]
WIDTH = Q("120.04")
T = Q(".9999")
G = {"0.322": Q(".300"), "1/3": Q(".285")}


class Row(TypedDict):
    r: str
    m: int
    restart: int
    owners: list[int]
    lifts: list[int]  # 90-degree quadrant indices, including winding
    sites: list[list[float]]  # exact decimal Cartesian coordinates


def quadrant(v: V, k: int) -> bool:
    x, y = v
    swap = ((x, y), (y, neg(x)), (neg(x), neg(y)), (neg(y), x))
    return min(a[0] for a in swap[k % 4]) > 0


def before(k: int, v: V, l: int, w: V) -> bool:
    return k < l or (k == l and add(mul(v[0], w[1]), neg(mul(v[1], w[0])))[0] > 0)


def certify(row: Row) -> tuple[Q, Q]:
    r, g, m = Q(row["r"]), G[row["r"]], row["m"]
    owners, lifts = row["owners"], row["lifts"]
    ps = [tuple(Q(str(q)) for q in p) for p in row["sites"]]
    n = 2*m
    need(m in (24, 32) and len(owners) == n and set(owners) <= {0, 1, 2}
         and len(lifts) == n and len(ps) == n+6 and all(len(p) == 4 for p in ps), "shape")
    labels = owners+[0, 0, 1, 1, 2, 2]
    cs = extreme(r)
    hh = [p[2]**2+p[3]**2 for p in ps]
    for i, (x, y, _, _) in enumerate(ps):
        size = x*x+y*y+hh[i]
        need(size <= r and hh[i] >= g*g, "ball and slab gate")
        own = labels[i]
        ds = [add(scale(a, x), scale(b, y)) for a, b in cs]
        ct = [add(enc(size+r), scale(d, Q(-2)))[1] for d in ds]
        need(max(ct) <= U and Q(ct[own], U) < T*T, "contact distances")
        need(all(ds[own][0] > d[1] for j, d in enumerate(ds) if j != own), "nearest owner")
        need(hh[i] >= hh[n+2*own], "gate")

    vs = [(enc(p[2]), enc(p[3])) for p in ps[:n]]
    need(all(quadrant(v, k) for v, k in zip(vs, lifts, strict=True)), "lift")
    c, s = ray(-WIDTH)
    prev: tuple[int, V] = (0, (enc(Q(1)), enc(Q(0))))
    for i in range(0, n, 2):
        a, b = vs[i:i+2]
        ka, kb = lifts[i:i+2]
        bc = (add(mul(c, b[0]), neg(mul(s, b[1]))), add(mul(s, b[0]), mul(c, b[1])))
        # 90 < WIDTH < 180, so shifting left lands one or two quadrants back.
        kk = [k for k in (kb-1, kb-2) if quadrant(bc, k)]
        need(len(kk) == 1, "shifted lift")
        need(before(kk[0], bc, *prev) and before(kk[0], bc, ka, a)
             and before(ka, a, kb, b), "cover or span")
        if i:
            need(before(*prev, ka, a), "increasing starts")
        prev = ka, a
    need(before(2, ray(Q(240)), *prev), "last window")

    mins = [Q(1), Q(1)]
    for i, j in combinations(range(len(ps)), 2):
        dsq = sum(((a-b)**2 for a, b in zip(ps[i], ps[j], strict=True)), Q(0))
        need(dsq <= 1, "site-site diameter")
        if i % 2 == 0 and j == i+1:
            k = int(i >= n)
            mins[k] = min(mins[k], dsq)
    need(mins[1] > T*T, "anchor length")
    return mins[0], mins[1]


def lower(sq: Q) -> str:
    q = isqrt(sq.numerator*10**24//sq.denominator)
    return f"{q//10**12}.{q%10**12:012d}"


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "witnesses.json"
    rows: list[Row] = json.loads(path.read_text())
    for row in rows:
        d, a = certify(row)
        print(row["r"], row["m"], row["restart"], lower(d), lower(a),
              "STRICT" if d > T*T else "subthreshold")
