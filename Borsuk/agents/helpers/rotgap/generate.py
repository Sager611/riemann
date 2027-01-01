"""Exact outward constants for eight approximate-rotation tiles."""
from fractions import Fraction as F
from itertools import product
import sys
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = 10**9
INF = 10**6 * D
Q = 2**64                       # internal scale; all strip endpoints are exact
CHORDS, SUPPORT = 512, 128
Pair = tuple[int, int]
Band = tuple[int, int, int]
GAPS = [500_000, 1_000_000, 2_000_000, 3_000_000, 5_000_000, 7_000_000,
        10_000_000, 15_000_000, 20_000_000, 30_000_000, 50_000_000,
        70_000_000, 100_000_000, 150_000_000, 200_000_000, 300_000_000, 500_000_000]
R2_LO, R2_HI = F(1569, 5000), F(1, 3)
CUTS = R2_LO, (R2_LO+R2_HI)/2, R2_HI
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


def lattice_hi(x: F) -> int:
    return ceildiv(x.numerator*Q, x.denominator)


def actual_units(r: int, rings: list[Band], diameter: F, eps: F) -> tuple[int, list[Band]]:
    p, q = diameter.numerator, diameter.denominator
    return (ceildiv(r*p, q) + lattice_hi(eps),
            [(a*p//q, ceildiv(b*p, q), h*p//q) for a, b, h in rings])


def slab(r: int, rings: list[Band], s: int, sign: int, diameter: int) -> Pair:
    if s > r:
        return 1, 0
    w = root(r*r-s*s)
    lo, hi = -w, w
    for a, b, h in rings:
        if s+h > diameter:
            return 1, 0
        w = root(diameter*diameter - (s+h)**2)
        if sign < 0:
            a, b = -b, -a
        lo, hi = max(lo, a-w), min(hi, b+w)
    return lo, hi


def ratio(a: int, s: int, t: int) -> int:
    if a >= 0:
        return ceildiv(D*a, s) if s else INF
    return ceildiv(D*a, t)


def grid_step(cap: F, count: int) -> int:
    return ceildiv(Q*cap.numerator, count*cap.denominator)


def frontier(
    r: int, rings: list[Band], sign: int, increments: list[int], cap: F, diameter: int
) -> list[list[Pair]]:
    step = grid_step(cap, CHORDS)
    slabs = [slab(r, rings, i*step, sign, diameter) for i in range(CHORDS)]
    # Only the strip balls widen: the chord still has length one.
    ds = [Q*Q-min(i*step, Q)**2 for i in range(2*CHORDS+1)]
    lows, highs = [isqrt(x) for x in ds], [root(x) for x in ds]
    bests: list[dict[int, int]] = [{} for _ in increments]
    for i, (a, b) in enumerate(slabs):
        if a > b:
            continue
        for j, (c, e) in enumerate(slabs):
            if (i+j)*step > Q:
                break
            if c > e:
                continue
            dl, dh = lows[i+j+2], highs[i+j]
            if a-e > dh or b-c < dl:
                continue
            amax, bmax = min(b, e+dh), min(e, b-dl)
            for k, shift in enumerate(increments):
                u = ratio(amax+shift, i*step, (i+1)*step)
                v = ratio(bmax+shift, j*step, (j+1)*step)
                best = bests[k]
                if u not in best or v > best[u]:
                    best[u] = v
    fronts: list[list[Pair]] = []
    for best in bests:
        out: list[Pair] = []
        for u, v in sorted(best.items(), reverse=True):
            if not out or v > out[-1][1]:
                out.append((u, v))
        assert out and all(abs(x) < INF or x == INF for row in out for x in row)
        fronts.append(out)
    return fronts


def support(r: int, rings: list[Band], cap: F, diameter: int) -> list[Band]:
    step = grid_step(cap, SUPPORT)
    out: list[Band] = []
    for i in range(SUPPORT):
        a, b = slab(r, rings, i*step, 1, diameter)
        if a <= b:
            out.append((a*D//Q, ceildiv(b*D, Q), ceildiv((i+1)*step*D, Q)))
    return out


def ring_tiles() -> list[tuple[int, list[Band]]]:
    th0, th1, th2 = map(theta, CUTS)
    rt = list(zip(CUTS[:-1], CUTS[1:], (th1[0], th2[0]), (th0[1], th1[1])))
    half = list(zip(UNIT[:-1], UNIT[1:]))
    return [ring_boxes(*r, *a, *l) for r, a, l in product(rt, half, half)]


def main() -> None:
    eps = F(sys.argv[1])
    tau = F(sys.argv[2])
    assert 0 < eps <= F(1, 1000) and F(24, 5)*eps <= tau <= 5*eps
    diameter = F(100001, 100000)
    assert R2_LO*diameter**2 <= F(157, 500)
    support_cap, chord_cap = diameter/2, diameter/2 + eps
    support_ball, chord_ball = lattice_hi(diameter), lattice_hi(diameter+eps)
    print(f'D={diameter}; support cap={support_cap}; strip cap={chord_cap}', file=sys.stderr)
    gaps = [0] + [g for g in GAPS if F(g, D) > tau]
    tiers = [tau] + [F(g, D) for g in gaps[1:]]
    shifts = [ceildiv(x.numerator*Q, x.denominator) for x in (eps/g for g in tiers)]
    for i, (g, shift) in enumerate(zip(tiers, shifts)):
        print(f'tier {i}: g={g} lambda={eps/g} shift={shift}/2^64', file=sys.stderr)
    with (HERE/"tiles.txt").open("w") as out:
        print(len(gaps), *gaps, tau.numerator, tau.denominator, file=out)
        for i, (r, rings) in enumerate(ring_tiles(), 1):
            r, rings = actual_units(r, rings, diameter, F(0))
            box = support(r, rings, support_cap, support_ball)
            print(len(box), *(v for row in box for v in row), file=out)
            for sign in (1, -1):
                fronts = frontier(r + lattice_hi(eps), rings, sign, shifts, chord_cap, chord_ball)
                print(i, sign, *(len(f) for f in fronts), file=sys.stderr, flush=True)
                for f in fronts:
                    print(len(f), *(v for row in f for v in row), file=out)


if __name__ == "__main__":
    main()
