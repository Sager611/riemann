r"""cert_u1p_row.py - row-wide certificate of U1P(beta) (PATCH.md §9): for every r in [R0, R1], every contact triangle inscribed in
the circle of radius sqrt r in W with central angles A, B, C = 360 - A - B all <= thmax(r) = 2 asin(1/(2 sqrt r)) (sides <= 1,
centre in the hull), every cell k and all u, v in the closed W-Voronoi cell of p_k with s(u), s(v) >= 0:
    |u - v|^2 + (s(u) + min(beta, s(v)))^2 < T^2,   s(u)^2 = min(r - |u|^2, min_j (1 - |u - p_j|^2)).
(So a point of Omega_3(r) is never T-far from a same-part point with |b| <= beta.)  Nested branch and bound with outward mpmath
intervals: outer boxes (r, A, B), inner boxes (u, v); an outer box is split when its inner search exceeds INNER boxes.
Usage: cert_u1p_row.py beta T2num/T2den R0 R1 INNER"""
import sys
from fractions import Fraction as F
from mpmath import iv, mpf, mp
import mpmath
mp.dps = 30
iv.dps = 30
BETA = iv.mpf(sys.argv[2 - 1]); T2f = F(sys.argv[2]); T2 = iv.mpf(T2f.numerator) / T2f.denominator
R0, R1 = F(sys.argv[3]), F(sys.argv[4]); INNER = int(sys.argv[5])
import os as _os
_th = F(_os.environ.get('THICK', '0')); THICK = iv.mpf(_th.numerator) / _th.denominator   # x may lie in the THICK-thickened cell (|u - p_k|^2 <= |u - p_j|^2 + THICK)
def I(a, b): return iv.mpf([a, b])
def sq(a): return a * a if not (a.a < 0 < a.b) else iv.mpf([0, max(abs(a.a), abs(a.b)) ** 2])
def thmax(r):
    """upper bound (deg) for the largest admissible central angle at radius^2 r (float or Fraction); conservative: + 1e-12"""
    r = mpf(r.numerator) / r.denominator if isinstance(r, F) else mpf(r)
    return float(2 * mpmath.asin(1 / (2 * mpmath.sqrt(r))) * 180 / mpmath.pi) + 1e-12
def inner(r, P, k):
    rho = float(mpf(iv.sqrt(r).b)) + 1e-12
    def d2(ux, uy, p): return sq(ux - p[0]) + sq(uy - p[1])
    def s2(ux, uy):
        vals = [r - (sq(ux) + sq(uy))] + [1 - d2(ux, uy, p) for p in P]
        return iv.mpf([min(v.a for v in vals), min(v.b for v in vals)])
    def feas(ux, uy, thick=False):
        if (sq(ux) + sq(uy) - r).a > 0: return False
        if any((d2(ux, uy, p) - 1).a > 0 for p in P): return False
        return all((d2(ux, uy, P[k]) - d2(ux, uy, P[j]) - (THICK if thick else 0)).a <= 0 for j in range(3) if j != k)
    stack = [[(-rho, rho)] * 4]; nb = 0
    while stack:
        box = stack.pop(); nb += 1
        if nb > INNER: return False, nb
        ux, uy, vx, vy = [I(a, b) for a, b in box]
        if not (feas(ux, uy, thick=True) and feas(vx, vy)): continue
        su, sv = s2(ux, uy), s2(vx, vy)
        if su.b < 0 or sv.b < 0: continue
        a = iv.sqrt(iv.mpf([0, su.b])); b = iv.sqrt(iv.mpf([0, sv.b])); b = iv.mpf([0, min(b.b, BETA.b)])
        ub = (sq(ux - vx) + sq(uy - vy) + sq(a + b)).b
        if ub < T2.a: continue
        w = [hi - lo for lo, hi in box]; i = max(range(4), key=lambda t: w[t])
        if w[i] < 1e-6: return False, nb
        m = (box[i][0] + box[i][1]) / 2; b1 = list(box); b1[i] = (box[i][0], m); b2 = list(box); b2[i] = (m, box[i][1]); stack += [b1, b2]
    return True, nb
def contacts(rb, Ab, Bb):
    rr = I(*rb); rho = iv.sqrt(rr); A = I(*Ab); B = I(*Bb)
    angs = [iv.mpf(90), 90 + A, 90 + A + B]
    return rr, [(rho * iv.cos(a * iv.pi / 180), rho * iv.sin(a * iv.pi / 180)) for a in angs]
import math
r0 = math.nextafter(float(R0), -math.inf); r1 = math.nextafter(float(R1), math.inf)     # outward: [r0, r1] contains [R0, R1]
if not (F(r0) <= R0 and F(r1) >= R1): raise SystemExit('radial rounding')
def half_sin_lo(t):    # directed lower bound of sin(t/2) for an angle t (deg, float) with 0 < t/2 <= 90
    return (iv.sin(iv.mpf(t) * iv.pi / 360)).a
def inv2sqrt_hi(r):    # directed upper bound of 1/(2 sqrt r) for a float r
    return (1 / (2 * iv.sqrt(iv.mpf(r)))).b
th_hi = thmax(R0) + 1e-9
if not half_sin_lo(th_hi) > inv2sqrt_hi(r0): raise SystemExit('th_hi is not an upper bound of thmax(R0)')   # so every admissible angle < th_hi
th_lo = 360 - 2 * th_hi - 1e-9
stack = [((r0, r1), (th_lo, th_hi), (th_lo, th_hi))]; outer = 0; inner_tot = 0; skipped = 0
while stack:
    rb, Ab, Bb = stack.pop(); outer += 1
    # skip only if some angle is certainly > thmax(r) for every r in the box: sin(angle_lo / 2) > 1/(2 sqrt(r_lo)) (directed)
    Clo = (iv.mpf(360) - iv.mpf(Ab[1]) - iv.mpf(Bb[1])).a
    lim = inv2sqrt_hi(rb[0])
    if any(0 < t <= 180 and half_sin_lo(t) > lim for t in (Ab[0], Bb[0], Clo if Clo < 180 else mpf(180))) or Clo > 180: skipped += 1; continue
    rr, P = contacts(rb, Ab, Bb); ok = True
    for k in range(3):
        good, nb = inner(rr, P, k); inner_tot += nb
        if not good: ok = False; break
    if ok: continue
    wr, wa, wb = (rb[1] - rb[0]) / 0.004, (Ab[1] - Ab[0]) / 4.0, (Bb[1] - Bb[0]) / 4.0
    if max(wr, wa, wb) < 1e-3: print('FAILED outer box', rb, Ab, Bb, flush=True); stack = None; break
    if wr >= wa and wr >= wb: m = (rb[0] + rb[1]) / 2; stack += [((rb[0], m), Ab, Bb), ((m, rb[1]), Ab, Bb)]
    elif wa >= wb: m = (Ab[0] + Ab[1]) / 2; stack += [(rb, (Ab[0], m), Bb), (rb, (m, Ab[1]), Bb)]
    else: m = (Bb[0] + Bb[1]) / 2; stack += [(rb, Ab, (Bb[0], m)), (rb, Ab, (m, Bb[1]))]
    if outer % 50 == 0: print(f'outer {outer}, stack {len(stack)}, inner boxes {inner_tot}', flush=True)
ok = stack is not None and not stack
print(f'U1P row (THICK {_th}, beta {sys.argv[1]}, T^2 {sys.argv[2]}, r in [{sys.argv[3]}, {sys.argv[4]}]): outer boxes {outer} (invalid skipped {skipped}), '
      f'inner boxes {inner_tot}; {"CERTIFIED" if ok else "NOT certified"}', flush=True)
