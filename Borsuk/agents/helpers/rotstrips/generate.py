"""Exact outward constants for rotmerid's eight tiles; run from any directory."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = 10**9
INF = 10**6 * D
Q = 2**64                       # internal scale; all strip endpoints are exact
CHORDS, SUPPORT = 512, 128
Pair = tuple[int, int]
Band = tuple[int, int, int]
Tile = tuple[list[Pair], list[Pair], list[Band]]
CUTS = F(157, 500), F(971, 3000), F(1, 3)
UNIT = F(0), F(1, 2), F(1)


def ceildiv(p: int, q: int) -> int:
    return -(-p // q)


def atan_inv(n: int) -> tuple[F, F]:
    x = F(1, n)
    v = sum(((-1)**k * x**(2*k+1) / (2*k+1) for k in range(28)), F(0))
    return v, v + x**57 / 57


al, ah = atan_inv(5)
bl, bh = atan_inv(239)
PI = 16*al - 4*bh, 16*ah - 4*bl


def trig(x: F, power: int) -> tuple[F, F]:
    """Alternating Taylor partial sums with 18 and 19 terms, sin or cos."""
    assert 0 <= x <= F(3, 2) and power in (0, 1)
    term = x if power else F(1)
    total = F(0)
    for k in range(18):
        total += term
        m = power + 2*k
        term *= -x*x / ((m+1)*(m+2))
    # For cosine the first pair need not decrease; the tail still does.
    return total, total + term


def theta(r2: F) -> tuple[F, F]:
    """Enclose asin(1/(2 sqrt(r2))) on a dyadic mesh."""
    target = 1/(4*r2)
    lo, hi = 0, 3*Q//2
    assert F(hi, Q) < PI[0]/2 and trig(F(hi, Q), 1)[0]**2 > target
    while hi - lo > 1:
        m = (lo + hi)//2
        sl, sh = trig(F(m, Q), 1)
        if sh <= 0 or sh**2 < target:
            lo = m
        elif sl >= 0 and sl**2 > target:
            hi = m
        else:
            break                  # both original endpoints still certified
    return F(lo, Q), F(hi, Q)


def root(n: int) -> int:
    """Upper scaled square root of the integer radicand."""
    f = isqrt(n)
    return f + (f*f != n)


def ring_boxes(
    rlo2: F, rhi2: F, thlo: F, thhi: F, al: F, ah: F, ll: F, lh: F
) -> tuple[int, list[Band]]:
    rlo = isqrt(int(rlo2*Q*Q))
    x = rhi2*Q*Q
    rhi = root(ceildiv(x.numerator, x.denominator))
    pilo, pihi = PI
    pl = al*max(F(0), 3*thlo-pihi)
    ph = ah*max(F(0), 3*thhi-pilo)
    kl, kh = al + (1-al)*ll, ah + (1-ah)*lh
    # beta = (1-k) pi + (3k-2) theta. For true theta, beta grows in k.
    blo = (1-kl)*pilo + min((3*kl-2)*thlo, (3*kl-2)*thhi)
    bhi = (1-kh)*pihi + max((3*kh-2)*thlo, (3*kh-2)*thhi)
    assert 0 <= pl <= ph < pilo/2 and 0 <= blo <= bhi < pilo/2

    def axial(lo: F, hi: F) -> Band:
        clo = trig(hi, 0)[0]*rlo
        chi = trig(lo, 0)[1]*rhi
        slo = trig(lo, 1)[0]*rlo
        return (clo.numerator//clo.denominator,
                ceildiv(chi.numerator, chi.denominator),
                slo.numerator//slo.denominator)

    ap, bp, sp = axial(pl, ph)
    am, bm, sm = axial(blo, bhi)
    return rhi, [(ap, bp, sp), (-bm, -am, sm)]


def slab(r: int, rings: list[Band], s: int, sign: int) -> Pair:
    if s > r:
        return 1, 0
    w = root(r*r-s*s)
    lo, hi = -w, w
    for a, b, h in rings:
        if s+h > Q:
            return 1, 0
        w = root(Q*Q - (s+h)**2)
        if sign < 0:
            a, b = -b, -a
        lo, hi = max(lo, a-w), min(hi, b+w)
    return lo, hi


def ratio(a: int, s: int, t: int) -> int:
    if a >= 0:
        return ceildiv(D*a, s) if s else INF
    return ceildiv(D*a, t)


def frontier(r: int, rings: list[Band], sign: int) -> list[Pair]:
    step = Q//(2*CHORDS)
    slabs = [slab(r, rings, i*step, sign) for i in range(CHORDS)]
    ds = [Q*Q-(i*step)**2 for i in range(2*CHORDS+1)]
    lows, highs = [isqrt(x) for x in ds], [root(x) for x in ds]
    best: dict[int, int] = {}
    for i, (a, b) in enumerate(slabs):
        if a > b:
            continue
        for j, (c, e) in enumerate(slabs):
            if c > e:
                continue
            dl, dh = lows[i+j+2], highs[i+j]
            if a-e > dh or b-c < dl:
                continue
            u = ratio(min(b, e+dh), i*step, (i+1)*step)
            v = ratio(min(e, b-dl), j*step, (j+1)*step)
            if u not in best or v > best[u]:
                best[u] = v
    out: list[Pair] = []
    for u, v in sorted(best.items(), reverse=True):
        if not out or v > out[-1][1]:
            out.append((u, v))
    return out


def support(r: int, rings: list[Band]) -> list[Band]:
    step = Q//(2*SUPPORT)
    out: list[Band] = []
    for i in range(SUPPORT):
        a, b = slab(r, rings, i*step, 1)
        if a <= b:
            out.append((a*D//Q, ceildiv(b*D, Q), ceildiv((i+1)*step*D, Q)))
    return out


def ring_tiles() -> list[tuple[int, list[Band]]]:
    th0, th1, th2 = map(theta, CUTS)
    rt = list(zip(CUTS[:-1], CUTS[1:], (th1[0], th2[0]), (th0[1], th1[1])))
    half = list(zip(UNIT[:-1], UNIT[1:]))
    return [ring_boxes(*r, *a, *l) for r, a, l in product(rt, half, half)]


def header(tiles: list[Tile]) -> str:
    def data(rows: list[Pair] | list[Band]) -> str:
        items = ["{" + ",".join(map(str, row)) + "}" for row in rows]
        return "{\n" + "\n".join("      " + ",".join(items[i:i+4]) + ","
                                  for i in range(0, len(items), 4)) + "\n    }"

    lines = ["#pragma once", "#include <vector>", "",
             "// Generated by generate.py. Pair coordinates are ordered by axial a >= b.",
             "namespace rings {", "constexpr long long D=1000000000;",
             "struct Pair{long long u,v;};", "struct Band{long long lo,hi,s;};",
             "struct Tile{std::vector<Pair> north,south; std::vector<Band> boxes;};",
             "inline std::vector<Tile> tiles() { return {"]
    for north, south, boxes in tiles:
        lines.append("  { " + ", ".join(map(data, (north, south, boxes))) + " },")
    return "\n".join(lines + ["}; }", "} // namespace rings", ""])


def stats(tiles: list[Tile]) -> str:
    def extrema(rows: list[Pair], k: int) -> str:
        xs = [p[k] for p in rows if p[k] != INF]
        return f"{min(xs)}:{max(xs)}" + ("+inf" if len(xs) < len(rows) else "")

    lines = ["Certified grid: chord height width 1/1024; support height width 1/256.",
             "tile north/u range/v range; south/u range/v range; bands (integers scaled by D)"]
    for i, (north, south, boxes) in enumerate(tiles, 1):
        a, b = (f"{len(rows)}/{extrema(rows, 0)}/{extrema(rows, 1)}"
                for rows in (north, south))
        lines.append(f"{i}: {a}; {b}; {len(boxes)}")
    max_finite = max(abs(x) for n, s, boxes in tiles
                     for seq in (n, s, boxes) for row in seq for x in row if x != INF)
    assert max_finite < INF
    lines.append(f"Max absolute finite exported integer: {max_finite}; infinity: {INF}.")
    return "\n".join(lines) + "\n"


def main() -> None:
    inputs = ring_tiles()
    tiles = [(frontier(r, rings, 1), frontier(r, rings, -1), support(r, rings))
             for r, rings in inputs]
    tmp = HERE/"tiles.hpp.tmp"
    tmp.write_text(header(tiles))
    tmp.replace(HERE/"tiles.hpp")
    (HERE/"stats.txt").write_text(stats(tiles))
    (HERE/"ring_boxes.tsv").write_text(
        f"# scale {Q}; columns: tile, R upper, axial lo, axial hi, radial lower\n"
        + "".join(f"{i}\t{r}\t{a}\t{b}\t{h}\n"
                  for i, (r, rings) in enumerate(inputs, 1) for a, b, h in rings))


if __name__ == "__main__":
    main()
