"""Gap-aware outward strips for eight rotation-hull tiles."""
from fractions import Fraction as F
from itertools import product
import sys
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = 10**9
INF = 10**6 * D
Q = 2**64                       # internal scale; all strip endpoints are exact
CHORDS, SUPPORT, BINS = 512, 128, 128
Pair = tuple[int, int]
Band = tuple[int, int, int]
GAPS = [m*1000 for m in (250, 400, 500, 650, 800, 1000, 1300, 1700,
        2200, 2800, 3600, 4500, 5500, 7000, 9000, 12000, 16000, 22000,
        30000, 42000, 60000, 85000, 120000, 170000, 240000, 350000, 550000)]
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


WEAK, SHARP = F(17, 250), F(78, 625)
R, M, K0 = F(289, 500), F(221, 1000), F(6, 25)
D_MAX = F(10001, 10000)


def sqrt_hi(x: F) -> F:
    return F(root(ceildiv(x.numerator*Q*Q, x.denominator)), Q)


def parameters(xi: F, h: F) -> tuple[F, F, F]:
    diameter = 1 + xi
    assert 0 < xi <= D_MAX-1
    assert R*R > diameter**2/3 and R2_LO*diameter**2 <= F(157, 500)
    # Check h via conservative square-root brackets at worst diameter.
    assert F(316227, 100000)**2 < 10
    assert F(244949, 100000)**2 > 6
    assert F(316227, 100000)/diameter*((6-F(244949, 100000))/10-diameter**2/3) > WEAK
    assert h in (WEAK, SHARP)
    # Numeric check for the sharp-face profile at D_MAX, conditional on its proof.
    r = D_MAX**2/3
    assert SHARP**2 < (F(7, 25)**2)*r
    assert 2*r+sqrt_hi(5*r*SHARP**2/6)+sqrt_hi(2*r*(r-3*SHARP**2/4)/3) < 1
    d = diameter**2-1
    assert F(222, 1000)**2-d/4 > M*M
    a = F(97, 100)
    assert a > R and a*a < 1-K0*K0
    assert sqrt_hi(d/4)+R*K0/a < F(222, 1000)
    # rotosc §3: a nonpole chord has a nearly axial endpoint.
    m = 2*d/(h*h+2*d)
    b, slope, mmax = F(422, 1000), F(1057, 1000), F(2, 25)
    assert m < mmax and 1-R == b
    assert diameter**2*mmax < 4*(1-mmax)**2*b*(slope-1)
    mu = b-slope*m
    assert mu > F(1, 5)
    tau = d/(2*mu*h)
    return diameter, d, F(ceildiv(tau.numerator*D, tau.denominator), D)


def shift_hi(d: F, h: F, g: F) -> int:
    f = d/h
    return lattice_hi(min(sqrt_hi(d/2), f + sqrt_hi(f*f+2*f*R*g))/g)


def actual_units(r: int, rings: list[Band], diameter: F) -> tuple[int, list[Band]]:
    p, q = diameter.numerator, diameter.denominator
    return ceildiv(r*p, q), [(a*p//q, ceildiv(b*p, q), h*p//q) for a, b, h in rings]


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


def binned_caps(
    r: int, rings: list[Band], sign: int, tiers: list[F], cap: F, diameter: int, d: F, h: F
) -> list[tuple[int, list[Pair]]]:
    step = grid_step(cap, CHORDS)
    slabs = [slab(r, rings, i*step, sign, diameter) for i in range(CHORDS)]
    ds = [Q*Q-min(i*step, Q)**2 for i in range(2*CHORDS+1)]
    lows, highs = [isqrt(x) for x in ds], [root(x) for x in ds]
    increments: list[list[int]] = []
    cuts: list[int] = []
    ub = [shift_hi(d, h, g) for g in tiers]
    for n in range(BINS):
        m0 = F(min(n, BINS-1-n), BINS)
        m1 = m0 + F(1, BINS)
        eps = sqrt_hi(2*d*m1*(1-m1))
        increments.append([min(u, lattice_hi(eps/g)) for u, g in zip(ub, tiers)])
        cut = max(F(0), (h*m0-eps)/R)*D
        cuts.append(cut.numerator//cut.denominator)
    best = [[(-INF, -INF) for _ in tiers] for _ in cuts]
    for i, (a, b) in enumerate(slabs):
        if a > b:
            continue
        for j, (c, e) in enumerate(slabs):
            ij = i+j
            if (ij+2)*step*K0.denominator <= K0.numerator*Q:
                continue
            if ij*step > Q:
                break
            if c > e:
                continue
            dl, dh = lows[ij+2], highs[ij]
            if a-e > dh or b-c < dl:
                continue
            amax, bmax = min(b, e+dh), min(e, b-dl)
            # p=s/(s+t); extrema attained at opposite radial-box corners.
            lo, hi = i*BINS//(ij+1), min(BINS-1, (i+1)*BINS//(ij+1))
            for n in range(lo, hi+1):
                # The upper affine axial bound decreases in p (amax >= bmax).
                if ((BINS-n)*amax+n*bmax)*M.denominator < BINS*M.numerator*Q:
                    continue
                row = best[n]
                for k, shift in enumerate(increments[n]):
                    u = ratio(amax+shift, i*step, (i+1)*step)
                    v = ratio(bmax+shift, j*step, (j+1)*step)
                    row[k] = max(row[k][0], u), max(row[k][1], v)
    assert all(-INF <= x <= INF for row in best for pair in row for x in pair)
    return list(zip(cuts, best))


def support(r: int, rings: list[Band], cap: F, diameter: int) -> list[Band]:
    step = grid_step(cap, SUPPORT)
    out: list[Band] = []
    for i in range(SUPPORT):
        a, b = slab(r, rings, i*step, 1, diameter)
        if a <= b:
            out.append((a*D//Q, ceildiv(b*D, Q), ceildiv((i+1)*step*D, Q)))
    return out


def ring_tiles(split: bool) -> list[tuple[int, list[Band]]]:
    def rseg(lo: F, hi: F) -> tuple[F, F, F, F]:
        return lo, hi, theta(hi)[0], theta(lo)[1]

    half = list(zip(UNIT[:-1], UNIT[1:]))
    rt = [rseg(a, b) for a, b in zip(CUTS[:-1], CUTS[1:])]
    out = [ring_boxes(*r, *a, *l) for r, a, l in product(rt, half, half)]
    if split:
        mid = (CUTS[0]+CUTS[1])/2
        rq = [rseg(CUTS[0], mid), rseg(mid, CUTS[1])]
        q = [(F(0), F(1, 4)), (F(1, 4), F(1, 2))]
        out += [ring_boxes(*r, *a, *l) for r, a, l in product(rq, q, q)]
    return out


def main() -> None:
    xi = F(sys.argv[1])
    h = F(sys.argv[2])
    split = sys.argv[3] == '1'
    diameter, d, tau = parameters(xi, h)
    cap, ball = diameter/2, lattice_hi(diameter)
    print(f'D={diameter}; cap={cap}; tau={tau}', file=sys.stderr)
    gaps = [0] + [g for g in GAPS if F(g, D) > tau]
    tiers = [tau] + [F(g, D) for g in gaps[1:]]
    shifts = [shift_hi(d, h, g) for g in tiers]
    for i, (g, shift) in enumerate(zip(tiers, shifts)):
        print(f'tier {i}: g={g} lambda_upper={shift}/2^64', file=sys.stderr)
    with (HERE/"tiles.txt").open("w") as out:
        tiles = ring_tiles(split)
        print(len(gaps), *gaps, tau.numerator, tau.denominator, BINS, len(tiles), file=out)
        for i, (r, rings) in enumerate(tiles, 1):
            r, rings = actual_units(r, rings, diameter)
            box = support(r, rings, cap, ball)
            print(len(box), *(v for row in box for v in row), file=out)
            for sign in (1, -1):
                bins = binned_caps(r, rings, sign, tiers, cap, ball, d, h)
                print(i, sign, sum(row[0][0] != -INF for _, row in bins), file=sys.stderr, flush=True)
                for cut, row in bins:
                    print(cut, *(v for pair in row for v in pair), file=out)


if __name__ == "__main__":
    main()
