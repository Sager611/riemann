"""Outward-rounded replay for fixed-triangle active-gate witnesses."""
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
from check import U, add, enc, extreme, need, ray, scale  # noqa: E402

WIDTH = Q("120.04")
T = Q(".9999")
NS = (3, 5, 8, 12)
RGS = (("0.322", "0.30"), ("1/3", "0.285"))


class Row(TypedDict):
    r: str
    n: int
    omissions: list[int]
    owners: list[int]
    restart: int
    sites: list[list[float]]  # Cartesian coordinates, interpreted as exact decimals


def starts(word: list[int]) -> list[Q]:
    return [Q(120*j, len(word))+120*k for j, omit in enumerate(word)
            for k in range(3) if k != omit]


def certify(row: Row) -> tuple[Q, Q]:
    r, n, word, owners = Q(row["r"]), row["n"], row["omissions"], row["owners"]
    g = Q(dict(RGS)[row["r"]])
    need(n in NS and len(word) == n and set(word) <= {0, 1, 2}, "omissions")
    need(len(owners) == 4*n and set(owners) <= {0, 1, 2}, "designated owners")
    used = sorted(set(owners))
    points = [tuple(Q(str(q)) for q in site) for site in row["sites"]]
    need(len(points) == 4*n+2*len(used) and all(len(p) == 4 for p in points), "shape")
    labels = owners+[k for k in used for _ in range(2)]
    anchor = {k: 4*n+2*j for j, k in enumerate(used)}
    cs = extreme(r)
    hh = [p[2]**2+p[3]**2 for p in points]
    for i, p in enumerate(points):
        nn = p[0]**2+p[1]**2+hh[i]
        need(nn <= r and hh[i] >= g*g, "ball and slab gate")
        dots = [add(scale(x, p[0]), scale(y, p[1])) for x, y in cs]
        own = labels[i]
        ct = [add(enc(nn+r), scale(d, Q(-2)))[1] for d in dots]
        need(max(ct) <= U and Q(ct[own], U) < T*T, "site–contact distance or low contact")
        need(all(dots[own][0] > d[1] for j, d in enumerate(dots) if j != own),
             "strict nearest owner")
        need(hh[i] >= hh[anchor[own]], "owner eligibility or anchor order")
    for j, s in enumerate(starts(word)):
        l, u = ray(s), ray(s+WIDTH)
        for i in (2*j, 2*j+1):
            z, w = points[i][2:]
            need(add(scale(l[0], w), scale(l[1], -z))[0] > 0
                 and add(scale(u[1], z), scale(u[0], -w))[0] > 0, "window")
    ds: dict[tuple[int, int], Q] = {}
    for i, j in combinations(range(len(points)), 2):
        ds[i, j] = sum(((a-b)**2 for a, b in zip(points[i], points[j], strict=True)), Q(0))
        need(ds[i, j] <= 1, "site–site distance")
    low = min(ds[j, j+1] for j in anchor.values())
    need(low > T*T, "anchor must be long")
    # An unlisted long same-owner pair can only lower the true gate.
    return min(ds[j, j+1] for j in range(0, 4*n, 2)), low


def lower(sq: Q) -> str:
    digits = 12
    value = isqrt(sq.numerator*10**(2*digits)//sq.denominator)
    return f"{value//10**digits}.{value%10**digits:0{digits}d}"


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "witnesses.json"
    rows: list[Row] = json.loads(path.read_text())
    for row in rows:
        win, anch = certify(row)
        print(row["r"], row["n"], row["restart"], lower(win), lower(anch),
              "STRICT" if win > T*T else "subthreshold")
