r"""cert_zone.py - cert_sep.py restricted to RADIAL BINS: u in closed bin A, v in closed bin B, bins |u| in [k*521/3000, (k+1)*521/3000]
(k = 0, 1) and |u| >= 521/1500 (k = 2) — the 3x1 zones of zone_cp.py.  Usage: cert_zone.py CV A B THETA0 T2 MAXBOXES
Original description (cert_sep.py): interval branch-and-bound certificates for the b-angle SEPARATION of 0.999-far patch pairs at r = 1/3 (PATCH.md §11).
x = (u, b_x), y = (v, b_y) in Omega_3 with |b_x|, |b_y| >= 1/4 (patch points), u in the closed W-Voronoi cell 0, v in the closed cell
CV (CV = 0: same cell; CV = 1: different cells — every other pair of cells is equivalent by the D3 symmetry of the equilateral crux).
Claim SEP(CV, θ0): if the angle between b_x and b_y is <= θ0 then |x - y|^2 < T^2.
Proof reduction: |x - y|^2 = |u - v|^2 + a^2 + c^2 - 2 a c cos θ with a = |b_x| <= s(u), c = |b_y| <= s(v); for θ <= θ0 (cos θ0 < 0)
first replace θ by θ0 (-cos θ <= -cos θ0); the resulting bound |u - v|^2 + a^2 + c^2 + 2 |cos θ0| a c is increasing in a, c, so it is
<= |u - v|^2 + s(u)^2 + s(v)^2 + 2 |cos θ0| s(u) s(v); boxes with s^2 < 1/16 are not patch points.
Outward-rounded mpmath intervals; a box is closed when infeasible or its upper bound is < T^2.
Usage: cert_sep.py CV THETA0_num/den(deg) T2num/T2den MAXBOXES"""
import sys
from fractions import Fraction as F
from mpmath import iv, mpf
iv.dps = 30
CV = int(sys.argv[1]); BA, BB = int(sys.argv[2]), int(sys.argv[3]); TH = F(sys.argv[4]); T2f = F(sys.argv[5]); MAXB = int(sys.argv[6])
import os
NBINS = int(os.environ.get('NBINS', '3'))
RB = [F(521 * k, 1000 * NBINS) for k in range(NBINS)] + [None]        # closed bins [k*0.521/NB, (k+1)*0.521/NB], last unbounded
def inbin(ux, uy, k):
    q = sq(ux) + sq(uy); lo = RB[k]; hi = RB[k + 1]
    if hi is not None and q.a > (iv.mpf(hi.numerator) / hi.denominator) ** 2: return False
    if q.b < (iv.mpf(lo.numerator) / lo.denominator) ** 2: return False
    return True
T2 = iv.mpf(T2f.numerator) / T2f.denominator
C = -iv.cos(iv.mpf(TH.numerator) / TH.denominator * iv.pi / 180)      # |cos θ0| (θ0 > 90 deg)
if C.a <= 0 or TH > 180: raise SystemExit('need 90 < theta0 <= 180 deg')
B2 = iv.mpf(1) / 16
def sq(a): return a * a if not (a.a < 0 < a.b) else iv.mpf([0, max(abs(a.a), abs(a.b)) ** 2])
R2 = iv.mpf(1) / 3; R = iv.sqrt(R2)
P = [(iv.mpf(0), R), (-iv.mpf(1) / 2, -R / 2), (iv.mpf(1) / 2, -R / 2)]
def d2(ux, uy, p): return sq(ux - p[0]) + sq(uy - p[1])
def s2(ux, uy):
    vals = [R2 - (sq(ux) + sq(uy))] + [1 - d2(ux, uy, p) for p in P]
    return iv.mpf([min(v.a for v in vals), min(v.b for v in vals)])
def feas_dom(ux, uy):
    if (sq(ux) + sq(uy) - R2).a > 0: return False
    return all((d2(ux, uy, p) - 1).a <= 0 for p in P)
def feas_cell(ux, uy, k): return all((d2(ux, uy, P[k]) - d2(ux, uy, P[q])).a <= 0 for q in range(3) if q != k)
def ub(box):
    ux, uy, vx, vy = [iv.mpf([a, b]) for a, b in box]
    if not (feas_dom(ux, uy) and feas_dom(vx, vy)): return None
    if not (feas_cell(ux, uy, 0) and feas_cell(vx, vy, CV)): return None
    if not (inbin(ux, uy, BA) and inbin(vx, vy, BB)): return None
    su, sv = s2(ux, uy), s2(vx, vy)
    if su.b < B2.a or sv.b < B2.a: return None                       # not a patch point (|b|^2 >= 1/16 impossible)
    a2 = iv.mpf([0, su.b]); c2 = iv.mpf([0, sv.b])
    return (sq(ux - vx) + sq(uy - vy) + a2 + c2 + 2 * C * iv.sqrt(a2) * iv.sqrt(c2)).b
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
print(f'ZONE-SEP(cells 0,{CV}; bins {BA},{BB}; theta0 = {sys.argv[4]} deg; T^2 = {sys.argv[5]}): boxes {nbox}, closed {closed}, largest closed upper bound {worst:.6f}; '
      f'{"CERTIFIED" if ok else "NOT certified"}', flush=True)
