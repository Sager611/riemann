r"""cert_u12.py - interval branch-and-bound certificates for the margins of Rule U'' at r = 1/3 (open3b, PATCH.md §8).
W-plane coordinates u = x_W (2D); contacts p_k at angles 90/210/330 deg on the circle of radius R = 1/sqrt3.  For u in the W-projection
region Dom = {|u| <= R, |u - p_k| <= 1}: s(u) := sqrt(min(R^2 - |u|^2, min_k (1 - |u - p_k|^2))) is the largest possible |b| of a
point of Omega_3 over u.
 U1(beta): for u, v in Dom ∩ Vor_0 (closer to p_0 than to p_1, p_2):  |u - v|^2 + (min(beta, s(u)) + min(beta, s(v)))^2 < T^2.
 U2(beta): for u, v in Dom with s(u), s(v) >= beta:                    |u - v|^2 + s(u)^2 + s(v)^2 < T^2.
 U1P(beta): as U1 but only v is clipped (|b_y| <= beta, |b_x| <= s(u) free): a point of any |b| is never T-far from a same-part
 point with |b| <= beta.
(U1 bounds same-Voronoi-part pairs with |b| <= beta, opposite b's being extremal; U2 bounds pairs with |b| >= beta whose b's make an
angle <= 90 deg.)  Outward-rounded mpmath intervals; a box is closed when it is infeasible or its upper bound is < T^2.
Usage: cert_u12.py WHICH beta T2num/T2den MAXBOXES"""
import sys
from fractions import Fraction as F
from mpmath import iv, mpf
iv.dps = 30
WHICH, BETA, T2, MAXB = sys.argv[1], iv.mpf(sys.argv[2]), iv.mpf(F(sys.argv[3]).numerator) / F(sys.argv[3]).denominator, int(sys.argv[4])
def sq(a): return a * a if not (a.a < 0 < a.b) else iv.mpf([0, max(abs(a.a), abs(a.b)) ** 2])
import os
if os.environ.get('ROW'):                       # ROW='r,A,B': contacts on the circle of radius sqrt r at angles 90, 90+A, 90+A+B (deg)
    rr_, A_, B_ = [F(t) for t in os.environ['ROW'].split(',')]
    R2 = iv.mpf(rr_.numerator) / rr_.denominator; R = iv.sqrt(R2)
    angs = [iv.mpf(90), iv.mpf(90) + iv.mpf(A_.numerator) / A_.denominator, iv.mpf(90) + iv.mpf((A_ + B_).numerator) / (A_ + B_).denominator]
    P = [(R * iv.cos(a * iv.pi / 180), R * iv.sin(a * iv.pi / 180)) for a in angs]
    for p in P:
        for q in P:
            if (sq(p[0] - q[0]) + sq(p[1] - q[1]) - 1).a > 0: raise SystemExit('contact sides > 1')
else:
    R2 = iv.mpf(1) / 3; R = iv.sqrt(R2)
    P = [(iv.mpf(0), R), (-iv.mpf(1) / 2, -R / 2), (iv.mpf(1) / 2, -R / 2)]
def d2(ux, uy, p): return sq(ux - p[0]) + sq(uy - p[1])
def s2(ux, uy):
    """interval enclosure of s(u)^2 = min(R^2 - |u|^2, min_k (1 - |u - p_k|^2))"""
    vals = [R2 - (sq(ux) + sq(uy))] + [1 - d2(ux, uy, p) for p in P]
    lo = min(v.a for v in vals); hi = min(v.b for v in vals)
    return iv.mpf([lo, hi])
def feas_dom(ux, uy):
    if (sq(ux) + sq(uy) - R2).a > 0: return False
    return all((d2(ux, uy, p) - 1).a <= 0 for p in P)
CELL = int(os.environ.get('CELL', '0'))
THICK = iv.mpf(F(os.environ.get('THICK', '0')).numerator) / F(os.environ.get('THICK', '0')).denominator
def feas_vor0(ux, uy, thick=False):
    """closed cell of p_CELL; with thick=True the THICK-thickened cell |u - p_CELL|^2 <= |u - p_k|^2 + THICK"""
    return all((d2(ux, uy, P[CELL]) - d2(ux, uy, P[k]) - (THICK if thick else 0)).a <= 0 for k in range(3) if k != CELL)
def ub(box):
    ux, uy, vx, vy = [iv.mpf([a, b]) for a, b in box]
    if not (feas_dom(ux, uy) and feas_dom(vx, vy)): return None
    su, sv = s2(ux, uy), s2(vx, vy)
    if su.b < 0 or sv.b < 0: return None
    duv = sq(ux - vx) + sq(uy - vy)
    if WHICH in ('U1', 'U1P'):
        if not (feas_vor0(ux, uy, thick=(WHICH == 'U1P')) and feas_vor0(vx, vy)): return None
        a = iv.sqrt(iv.mpf([0, max(su.b, 0)])); b = iv.sqrt(iv.mpf([0, max(sv.b, 0)]))
        if WHICH == 'U1': a = iv.mpf([0, min(a.b, BETA.b)])
        b = iv.mpf([0, min(b.b, BETA.b)])
        return (duv + sq(a + b)).b
    else:
        if su.b < (BETA * BETA).a or sv.b < (BETA * BETA).a: return None
        return (duv + iv.mpf([0, su.b]) + iv.mpf([0, sv.b])).b
r = float(mpf(R.b)) + 1e-12
stack = [[(-r, r), (-r, r), (-r, r), (-r, r)]]; closed = 0; worst = 0.0; nbox = 0
while stack:
    box = stack.pop(); nbox += 1
    if nbox > MAXB: print('BOX LIMIT reached; open boxes', len(stack) + 1); break
    u = ub(box)
    if u is None: closed += 1; continue
    if u < T2.a: closed += 1; worst = max(worst, float(u)); continue
    w = [b - a for a, b in box]; i = max(range(4), key=lambda t: w[t])
    if w[i] < 1e-7: print('FAILED box (cannot close):', box, 'ub', float(u)); stack = None; break
    m = (box[i][0] + box[i][1]) / 2
    b1 = list(box); b1[i] = (box[i][0], m); b2 = list(box); b2[i] = (m, box[i][1]); stack += [b1, b2]
ok = stack is not None and not stack and nbox <= MAXB
print(f'{WHICH}(beta = {sys.argv[2]}, T^2 = {sys.argv[3]}): boxes {nbox}, closed {closed}, largest closed upper bound {worst:.6f}; '
      f'{"CERTIFIED" if ok else "NOT certified"}')
