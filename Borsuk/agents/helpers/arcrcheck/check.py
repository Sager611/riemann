"""Exact replay of the 60 R_n witnesses. Python standard library only."""
import json
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from typing import NotRequired, TypedDict

U, D = 10**32, 10**13
ONE = D**2
TARGET = Q(".999998") ** 2 * ONE
WIDTH = Q("120.04")
NS = (4, 6, 8, 12)
RS = (Q(".322"), Q(".3277"), Q(".331"), Q(1, 3))
GS = tuple(map(Q, (".30", ".29", ".285")))
ROOT = Path(__file__).resolve().parent.parent

I = tuple[int, int]
Pt = tuple[int, int, int, int]
Contact = tuple[I, I]
Raw = list[Q]


class Row(TypedDict):
    n: int
    r: Q
    g: Q
    slab: NotRequired[int]
    omission: NotRequired[str]
    omissions: NotRequired[list[int]]
    word: NotRequired[str]
    gap0: NotRequired[Q]
    gap1: NotRequired[Q]
    gap2: NotRequired[Q]
    sites: NotRequired[list[Raw]]
    points: NotRequired[list[Raw]]


def need(ok: bool, label: str) -> None:
    if not ok:
        raise ValueError(label)


def enc(x: Q) -> I:
    a = x.numerator * U
    b = x.denominator
    return a // b, -(-a // b)


def add(a: I, b: I) -> I:
    return a[0] + b[0], a[1] + b[1]


def neg(a: I) -> I:
    return -a[1], -a[0]


def scale(a: I, x: Q) -> I:
    if x < 0:
        return scale(neg(a), -x)
    return (a[0] * x.numerator // x.denominator,
            -(-a[1] * x.numerator // x.denominator))


def mul(a: I, b: I) -> I:
    p = tuple(x * y for x in a for y in b)
    return min(p) // U, -(-max(p) // U)


def root(a: I) -> I:
    need(a[0] >= 0, "negative radical")
    return isqrt(a[0] * U), isqrt(a[1] * U) + 1


def atan_inv(k: int) -> I:
    # First 27 terms; the next term bounds the remainder.
    s = sum((Q((-1)**j, (2*j+1) * k**(2*j+1)) for j in range(27)), Q(0))
    return enc(s - Q(1, 55 * k**55))[0], enc(s)[1]


PI = add(scale(atan_inv(5), Q(16)), scale(atan_inv(239), Q(-4)))
need(PI[0] > 3*U and PI[1] < 4*U and factorial(36) > U, "Taylor bounds")


@cache
def ray(deg: Q) -> Contact:
    # Reduce to |deg| <= 45 and thus |x| <= 1.
    k = (deg + 45) // 90
    x = scale(PI, (deg - 90*k) / 180)
    xx = neg(mul(x, x))
    s, c = x, enc(Q(1))
    ts, tc = s, c
    for j in range(1, 18):
        ts = scale(mul(ts, xx), Q(1, (2*j) * (2*j+1)))
        tc = scale(mul(tc, xx), Q(1, (2*j-1) * (2*j)))
        s, c = add(s, ts), add(c, tc)
    s, c = (s[0]-1, s[1]+1), (c[0]-1, c[1]+1)
    return ((c, s), (neg(s), c), (neg(c), neg(s)), (s, neg(c)))[k % 4]


def rounded(a: I) -> int:
    k = round(Q((a[0]+a[1])*D, 2*U))
    # Explicit bound on displacement: <= one lattice unit per coordinate.
    need((k-1)*U <= a[0]*D <= a[1]*D <= (k+1)*U, "site rounding")
    return k


def points(rows: list[Raw], polar: bool) -> list[Pt]:
    out: list[Pt] = []
    for x, y, z, w in rows:
        if polar:
            c, s = ray(w)
            u, v = rounded(scale(c, z)), rounded(scale(s, z))
        else:
            u, v = rounded(enc(z)), rounded(enc(w))
        out.append((rounded(enc(x)), rounded(enc(y)), u, v))
    return out


def extreme(r: Q) -> tuple[Contact, Contact, Contact]:
    c = 1 - 1/(2*r)
    # A=acos(c) in [120,135); the third gap 360-2A is in (90,120].
    need(-Q(7, 10) < c <= -Q(1, 2), "extreme gap range")
    need(2*r*(1-c) == 1 and 2*r*(1-(2*c*c-1)) <= 1, "extreme contacts")
    R, ci, si = root(enc(r)), enc(c), root(enc(1-c*c))
    return ((R, (0, 0)), (mul(R, ci), mul(R, si)),
            (scale(R, 2*c*c-1), mul(R, scale(si, 2*c))))


def from_gaps(r: Q, gaps: tuple[Q, Q, Q]) -> tuple[Contact, Contact, Contact]:
    R = root(enc(r))
    a, b, _ = gaps
    contacts = tuple((mul(R, c), mul(R, s)) for c, s in (ray(Q(0)), ray(a), ray(a+b)))
    return contacts[0], contacts[1], contacts[2]


def variable(r: Q, supplied: tuple[Q, Q, Q]) -> tuple[tuple[Contact, Contact, Contact], bool]:
    a, b, _ = supplied
    for shrink in (Q(0), Q("1e-11")):
        aa, bb = a+(120-a)*shrink, b+(120-b)*shrink
        gaps = (aa, bb, 360-aa-bb)
        need(all(0 < t < 180 and abs(t-src) < Q("1e-10")
                 for t, src in zip(gaps, supplied, strict=True)), "variable gaps or displacement")
        if all(scale(add(enc(Q(1)), neg(ray(t)[0])), 2*r)[1] <= U for t in gaps):
            return from_gaps(r, gaps), bool(shrink)
    raise ValueError("variable contacts could not be enclosed below diameter one")


def ray_test(a: Contact, u: int, v: int, sign: int) -> tuple[bool, bool]:
    # The normal (u,v) coordinates here are integers; D just scales the determinant.
    c, s = a
    lo, hi = add(scale(c, Q(sign*v)), scale(s, Q(-sign*u)))
    return lo > 0, hi >= 0  # strictly inner, weakly outer


@dataclass(frozen=True)
class Replay:
    n: int
    r: Q
    slab: int
    omit: str
    minimum2: int
    moved: bool


def replay(family: str, data: Row) -> Replay:
    n, r, g = data["n"], Q(data["r"]), Q(data["g"])
    if r in (Q(".33333333"), Q(".3333333333333333")):
        r = Q(1, 3)
    slab = GS.index(g)
    need(RS[slab] <= r <= RS[slab+1] and r > Q(1, 4), "radius in slab / completion")
    eq, ext = family == "arcreq", family == "arcrext"
    moved = False
    if eq:
        need(3*r <= 1, "equilateral contacts")
        contacts = from_gaps(r, (Q(120),)*3)
        omit = data["omission"]
    elif ext:
        contacts = extreme(r)
        omit = "".join(map(str, data["omissions"]))
    else:
        need(data["slab"] == slab, "variable slab key")
        gaps = (Q(data["gap0"]), Q(data["gap1"]), Q(data["gap2"]))
        contacts, moved = variable(r, gaps)
        omit = data["word"]
    ps = points(data["points"] if eq else data["sites"], polar=not eq)
    need(n in NS and len(ps) == 4*n and len(omit) == n and set(omit) <= set("012"),
         "row shape / omission")
    p2 = [sum(x*x for x in p) for p in ps]
    for (x, y, u, v), s2 in zip(ps, p2, strict=True):
        need(s2 < r*ONE and u*u+v*v >= g*g*ONE, "site norm / height")
        for a, b in contacts:
            dot = add(scale(a, Q(x, D)), scale(b, Q(y, D)))
            upper = Q(s2, ONE) + r - Q(2*dot[0], U)
            need(upper <= 1, "site-contact distance")
    ix = 0
    for j, omitted in enumerate(omit):
        for k in range(3):
            if k == int(omitted):
                continue
            start = Q(120*j, n) + 120*k
            for _, _, u, v in ps[ix:ix+2]:
                for a, sign in ((start, 1), (start+WIDTH, -1)):
                    inner, outer = ray_test(ray(a), u, v, sign)
                    need(outer, "outside sector outer ray bound")
                    need(inner, "sector ray indeterminate")
            ix += 2
    minimum2 = ONE
    for j, k in combinations(range(len(ps)), 2):
        s2 = sum((x-y)**2 for x, y in zip(ps[j], ps[k], strict=True))
        need(s2 <= ONE, "site-site distance")
        if j % 2 == 0 and k == j+1:
            need(s2 > TARGET, "designated minimum")
            minimum2 = min(minimum2, s2)
    return Replay(n, r, slab, omit, minimum2, moved)


def main() -> None:
    for family, name in (("arcrext", "best"), ("arcreq", "witnesses"), ("arcrvar", "best")):
        data: dict[str, Row] | list[Row] = json.loads(
            (ROOT / family / (name+".json")).read_text(), parse_float=Q)
        if isinstance(data, dict):
            need(family == "arcrvar" and set(data) == {f"{n}-{s}" for n in NS for s in range(3)},
                 "variable key coverage")
            need(all(key == f"{row['n']}-{row['slab']}" for key, row in data.items()),
                 "variable key labels")
            raw = list(data.values())
        else:
            need(family != "arcrvar", "variable format")
            raw = data
        out: list[Replay] = []
        for row in raw:
            try:
                out.append(replay(family, row))
            except ValueError as exc:
                raise ValueError(f"{family}: n={row['n']} r={row['r']} gate={row['g']}: {exc}") from exc
        want = 12 if family == "arcrvar" else 24
        need(len(out) == want, "row count")
        need({(w.n, w.slab) for w in out} == {(n,s) for n in NS for s in range(3)}, "slab coverage")
        if want == 24:
            need({(w.n,w.slab,w.r) for w in out} ==
                 {(n,s,r) for n in NS for s in range(3) for r in RS[s:s+2]}, "endpoint coverage")
        w = min(out, key=lambda a: a.minimum2)
        floor = isqrt(w.minimum2)
        print(f"{family}: {want}/{want}; min floor {floor//D}.{floor%D:013d}; "
              f"n={w.n} r={w.r} g={GS[w.slab]} omit={w.omit}; "
              f"pair squared numerator={w.minimum2}")
        for w in out:
            if w.moved:
                print(f"  moved gaps: n={w.n} r={w.r} g={GS[w.slab]} omit={w.omit}")


if __name__ == "__main__":
    main()
