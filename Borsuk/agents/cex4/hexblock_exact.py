#!/usr/bin/env python3
"""cex4: EXACT check of the 27-point one-labelling TRI2 block (hexblock) at the crux, in w-coordinates over Q(sqrt3).
w = (mu_p, mu_q, mu_r, nu1, nu2), |x - y|^2 = |w - w'|^2 / 2, |x|^2 = |w|^2/2 - 1/6 (crux convention, R^2 = 1/3, unit triangle).
Points: contacts p, q, r; 12 in N(p): shallow g = u(60k) (a = 0), deep g = (sqrt3/2) u(30 + 60k) (a = 1/(2 sqrt3));
12 in N(q): c = (2/sqrt3) u(30 + 60k) (b = 0), deep c = u(60k) (b = 1/(2 sqrt3)).  Lift: 1/A = 1 + (|g|^2/2 + 3a^2)/(1 - 3a),
delta = aA, y: mu = (-delta, 1 + 2delta - A, A - delta), nu = A g;  z: mu = (1 + 2delta - A, -delta, A - delta), nu = -A c.
Checks (exact): sum mu = 1; |w|^2 <= 1 (ball); y on S(p,1), z on S(q,1); all pairs |w - w'|^2 <= 2; edge list; b-direction of
every point = an exact multiple of 30 deg.  Then TRI2 for labelling (p, q) [r = class 5]: every rotation alpha (critical values
30Z and generic ones), uniform half-open quarters [ , ) and ( , ], and all 16 mixed boundary conventions at alpha in 30Z."""
from fractions import Fraction as F
import itertools, json
class Q:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, Q) else Q(o); return Q(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q(-s.a, -s.b)
    def __sub__(s, o): return s + (-(o if isinstance(o, Q) else Q(o)))
    def __rsub__(s, o): return Q(o) - s
    def __mul__(s, o): o = o if isinstance(o, Q) else Q(o); return Q(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s): d = s.a * s.a - 3 * s.b * s.b; assert d != 0; return Q(s.a / d, -s.b / d)
    def __truediv__(s, o): o = o if isinstance(o, Q) else Q(o); return s * o.inv()
    def sign(s):
        a, b = s.a, s.b
        if b == 0: return (a > 0) - (a < 0)
        if a == 0: return (b > 0) - (b < 0)
        if a > 0 and b > 0: return 1
        if a < 0 and b < 0: return -1
        t = a * a - 3 * b * b          # sign of a + b sqrt3 when a, b have opposite signs
        return (1 if a > 0 else -1) * ((t > 0) - (t < 0))
    def __eq__(s, o): o = o if isinstance(o, Q) else Q(o); return s.a == o.a and s.b == o.b
    def __float__(s): return float(s.a) + float(s.b) * 3 ** 0.5
S3 = Q(0, 1); H = F(1, 2)
COS = {0: Q(1), 30: Q(0, H), 60: Q(H), 90: Q(0), 120: Q(-H), 150: Q(0, -H), 180: Q(-1), 210: Q(0, -H), 240: Q(-H), 270: Q(0), 300: Q(H), 330: Q(0, H)}
SIN = {t: COS[(90 - t) % 360] for t in COS}
def u(t): t %= 360; return (COS[t], SIN[t])
def dot(v, w): return sum((x * y for x, y in zip(v, w)), Q(0))
def lift(v, a, side):
    n2 = dot(v, v); A = Q(1) / (Q(1) + (n2 * F(1, 2) + 3 * a * a) / (Q(1) - 3 * a)); d = a * A
    mu = [-d, 1 + 2 * d - A, A - d] if side == 'p' else [1 + 2 * d - A, -d, A - d]
    nu = [A * x for x in v] if side == 'p' else [-(A * x) for x in v]
    return mu + nu, A, d
ad = Q(0, F(1, 6))     # 1/(2 sqrt3) = sqrt3/6
pts, lab, bdir = [], [], []
for i in range(3): w = [Q(0)] * 5; w[i] = Q(1); pts.append(w); lab.append('pqr'[i]); bdir.append(None)
for k in range(6):
    g = u(60 * k); w, A, d = lift(list(g), Q(0), 'p'); pts.append(w); lab.append('y_sh%d' % (60 * k)); bdir.append(60 * k)
for k in range(6):
    g = [Q(0, H) * x for x in u(30 + 60 * k)]; w, A, d = lift(g, ad, 'p'); pts.append(w); lab.append('y_dp%d' % (30 + 60 * k)); bdir.append(30 + 60 * k)
for k in range(6):
    c = [Q(0, F(2, 3)) * x for x in u(30 + 60 * k)]; w, A, d = lift(c, Q(0), 'q'); pts.append(w); lab.append('z_sh%d' % ((210 + 60 * k) % 360)); bdir.append((210 + 60 * k) % 360)
for k in range(6):
    c = list(u(60 * k)); w, A, d = lift(c, ad, 'q'); pts.append(w); lab.append('z_dp%d' % ((180 + 60 * k) % 360)); bdir.append((180 + 60 * k) % 360)
n = len(pts); ok = True
for i, w in enumerate(pts):
    ok &= (sum(w[:3], Q(0)) == Q(1)); ok &= dot(w, w).sign() <= 0 or (dot(w, w) - 1).sign() <= 0
    ok &= (dot(w, w) - 1).sign() <= 0
    if bdir[i] is not None:                       # nu = lambda u(theta), lambda > 0
        uu = u(bdir[i]); nu = w[3:]
        lam = dot(nu, uu); cross = nu[0] * uu[1] - nu[1] * uu[0]
        ok &= (cross == Q(0)) and lam.sign() > 0
def d2(i, j): v = [x - y for x, y in zip(pts[i], pts[j])]; return dot(v, v)       # = 2|x - y|^2
for i in range(3, 15): ok &= (d2(i, 0) == Q(2))
for i in range(15, 27): ok &= (d2(i, 1) == Q(2))
edges = []; maxd = None
for i in range(n):
    for j in range(i + 1, n):
        s = (d2(i, j) - 2).sign(); ok &= s <= 0
        if s == 0: edges.append((i, j))
print(json.dumps({'N': n, 'all_exact_checks': bool(ok), 'edges': len(edges), 'depths_deep': [str(float(pts[9][0]) * -1)]}))
cross = [(i, j) for i, j in edges if 3 <= i < 15 and 15 <= j < 27]
print('cross edges N(p)-N(q):', len(cross), ' b-angle differences:', sorted(set(((bdir[j] - bdir[i]) % 360) for i, j in cross)))
# TRI2 for labelling (p, q): blocked iff some cross edge has b_y in Q_j and b_z in Q_j'.  Quarters given by boundaries B_j = alpha + 90j
# and conventions eps_j in {0, 1}: boundary point B_j belongs to Q_j (eps=1) or Q_{j-1} (eps=0).  Angles are integers (degrees).
def quarter(theta, alpha, eps):
    t = (theta - alpha) % 360; j = int(t // 90)
    if t == 90 * j and t == t and eps[j] == 0: j = (j - 1) % 4      # boundary point assigned to the previous quarter
    return j
def free_choices(alpha, eps):
    fr = []
    for j in range(4):
        for jj in range(4):
            if jj == j: continue
            if not any(quarter(bdir[i], alpha, eps) == j and quarter(bdir[k], alpha, eps) == jj for i, k in cross): fr.append((j, jj))
    return fr
uni = {'[,)': (1, 1, 1, 1), '(,]': (0, 0, 0, 0)}
res = {}
for name, eps in uni.items():
    tot = 0
    for alpha2 in range(0, 720):                 # alpha = alpha2/2 degrees: covers 30Z (critical) and all generic cells
        al = F(alpha2, 2); fr = free_choices(al, eps); tot += len(fr)
    res[name] = tot
print('free choices over all rotations (step 0.5 deg), uniform conventions:', res)
mixed = []
for al in range(0, 90, 30):
    for eps in itertools.product((0, 1), repeat=4):
        fr = free_choices(F(al), eps)
        if fr: mixed.append((al, eps, fr))
print('mixed conventions at alpha in 30Z with a free choice:', len(mixed), mixed[:6])
