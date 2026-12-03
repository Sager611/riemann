#!/usr/bin/env python3
"""cex4: EXACT blocker of NC(β) BELOW r = 1/3 — construction + exact admissibility in Q(√3) with exact sign decisions (no floating point,
no sympy simplification): every coordinate is A + B√3 (A, B Fractions); a residual A + B√3 is <= 0 iff (A <= 0 and B <= 0) or
(A <= 0 < B and 3B² <= A²) or (B <= 0 < A and A² <= 3B²).  (Fix of reviewer 2026-12-03 ≈01:45: v1 used sympy N(·, 60) > 0.)
R = 3361/5822, a = 3360/6722, b = 5822/6722 (a² + b² = 1, 2Rb = 1).  Contacts p_k = R p̂_k, poles y_i = R b̂_i, crowns c_ik = y_i − u_ik
(u_ik = −a p̂_k + b b̂_i), pole partners z_i± = y_i − Rot_Π(120° i) w_±, w_± rational unit vectors with <w, b̂_0> >= b.
Writes PREFIX.json (all scalars rational strings) and PREFIX_X.npy.  Usage: nc_exact_below.py PREFIX [pol+ az+ pol− az− (deg)]"""
import sys, json, math, itertools, numpy as np
from fractions import Fraction as F
class Q3:
    __slots__ = ('a', 'b')
    def __init__(s, a=0, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return Q3(o) - s
    def __neg__(s): return Q3(-s.a, -s.b)
    def __mul__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, Q3) else Q3(o); return s.a == o.a and s.b == o.b
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        # opposite signs: compare a² with 3b²
        if a > 0: return 1 if a * a > 3 * b * b else (-1 if a * a < 3 * b * b else 0)
        return 1 if 3 * b * b > a * a else (-1 if 3 * b * b < a * a else 0)
    def __float__(s): return float(s.a) + float(s.b) * math.sqrt(3)
def dot(x, y): return sum((x[t] * y[t] for t in range(4)), Q3(0))
H = F(1, 2)
CS = {0: (Q3(1), Q3(0)), 90: (Q3(0), Q3(1)), 120: (Q3(-H), Q3(0, H)), 210: (Q3(0, -H), Q3(-H)), 240: (Q3(-H), Q3(0, -H)), 330: (Q3(0, H), Q3(-H))}
import os
if os.environ.get('TRAT'):
    tn, td = [int(x) for x in os.environ['TRAT'].split('/')]; t_ = F(tn, td)
    b = (1 - t_ * t_) / (1 + t_ * t_); a = 2 * t_ / (1 + t_ * t_); R = 1 / (2 * b)
else:
    R = F(3361, 5822); a = F(3360, 6722); b = F(5822, 6722)
if not (a * a + b * b == 1 and 2 * R * b == 1): raise SystemExit('FAIL: a^2 + b^2 != 1 or 2Rb != 1')
Ph = [[CS[t][0], CS[t][1], Q3(0), Q3(0)] for t in (90, 210, 330)]
Bh = [[Q3(0), Q3(0), CS[t][0], CS[t][1]] for t in (0, 120, 240)]
def rotPi(v, deg):
    c, s = CS[deg]; return [v[0], v[1], c * v[2] - s * v[3], s * v[2] + c * v[3]]
def stereo(q):
    n2 = sum(x * x for x in q); return [2 * q[0] / (n2 + 1), 2 * q[1] / (n2 + 1), 2 * q[2] / (n2 + 1), (n2 - 1) / (n2 + 1)]
def rational_unit_near(v, den=2000):
    x1, x2, x3, x4 = v; return stereo([F(round(t / (1 - x4) * den), den) for t in (x1, x2, x3)])
def wfloat(pol, az):
    pol, az = math.radians(pol), math.radians(az)
    return [math.sin(pol) * math.sin(az), 0.0, math.cos(pol), math.sin(pol) * math.cos(az)]   # coordinates (e1, e2, b̂_0, t_0)
PAR = [float(x) for x in (sys.argv[2:6] if len(sys.argv) >= 6 else (29.80, 0.35, 27.83, 177.25))]
wp = rational_unit_near(wfloat(PAR[0], PAR[1])); wm = rational_unit_near(wfloat(PAR[2], PAR[3]))
for w in (wp, wm):
    if sum(x * x for x in w) != 1: raise SystemExit('FAIL: partner direction not a unit vector')
    if not w[2] >= b: raise SystemExit('FAIL: partner outside the lens')
    if len(w) != 4: raise SystemExit('FAIL: dimension')
WpQ = [Q3(x) for x in wp]; WmQ = [Q3(x) for x in wm]
P = [[R * c for c in p] for p in Ph]; Y = [[R * c for c in bb] for bb in Bh]
U = {(i, k): [Q3(-a) * Ph[k][t] + Q3(b) * Bh[i][t] for t in range(4)] for i in range(3) for k in range(3)}
C = {(i, k): [Y[i][t] - U[(i, k)][t] for t in range(4)] for i in range(3) for k in range(3)}
Wp = [rotPi(WpQ, 120 * i) for i in range(3)]; Wm = [rotPi(WmQ, 120 * i) for i in range(3)]
Zp = [[Y[i][t] - Wp[i][t] for t in range(4)] for i in range(3)]; Zm = [[Y[i][t] - Wm[i][t] for t in range(4)] for i in range(3)]
pts = [('p%d' % k, P[k]) for k in range(3)] + [('y%d' % i, Y[i]) for i in range(3)] + [('c%d%d' % (i, k), C[(i, k)]) for i in range(3) for k in range(3)] \
      + [('z%d+' % i, Zp[i]) for i in range(3)] + [('z%d-' % i, Zm[i]) for i in range(3)]
ok = True; units = []; on_sphere = []
for nm, x in pts:
    s = (dot(x, x) - R * R).sign()
    if s > 0: print('OUTSIDE BALL', nm); ok = False
    if s == 0: on_sphere.append(nm)
for (an, x), (bn, y) in itertools.combinations(pts, 2):
    dxy = [x[t] - y[t] for t in range(4)]; s = (dot(dxy, dxy) - 1).sign()
    if s > 0: print('PAIR > 1', an, bn); ok = False
    if s == 0: units.append((an, bn))
s3sum = [P[0][t] + P[1][t] + P[2][t] for t in range(4)]
print('r = R^2 = %s = %.10f   EXACT admissibility (all |x|^2 <= R^2, all |x - y|^2 <= 1, signs decided in Q(sqrt3)): %s' % (R * R, float(R * R), ok))
print('contacts sum to 0:', all(c == 0 for c in s3sum), ' on the circumsphere:', on_sphere)
print('exact unit pairs (%d):' % len(units), ' '.join(a_ + '-' + b_ for a_, b_ in units))
if not ok: raise SystemExit('FAIL: not admissible — nothing written')
if len(pts) != 21 or any(len(x) != 4 for _, x in pts): raise SystemExit('FAIL: point count/dimension')
OUT = sys.argv[1]
np.save(OUT + '_X.npy', np.array([[float(c) for c in x] for _, x in pts]))
json.dump({'R': str(R), 'a': str(a), 'b': str(b), 'wp': [str(t) for t in wp], 'wm': [str(t) for t in wm], 'names': [n for n, _ in pts],
           'units': units, 'on_sphere': on_sphere}, open(OUT + '.json', 'w'), indent=1)
