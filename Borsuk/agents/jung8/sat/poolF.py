#!/usr/bin/env python3
"""jung8 K8-straddling pool P2LF: V + ALL two-level boundary points of Delta+ and Delta- (k = 2..8 high coordinates),
exact in K = Q(sqrt6, sqrt21) (qk.py).  Same conventions as pool.py.  Writes poolF.json."""
import json, itertools, sys
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from qk import el, add, sub, mul, scal, sign, to_float, to_str
r6, r21 = el(0, 1), el(0, 0, 1)
SOL = {2: (el(F(2, 3)), el(F(-1, 21))), 5: (el(F(1, 3)), el(F(-1, 6))), 8: (el(F(1, 6)), el(F(-1, 3))),
       3: (el(0, 0, F(1, 9)), el(F(1, 6), 0, F(-1, 18))),            # a = sqrt21/9, b = (3 - sqrt21)/18
       7: (el(0, 0, F(1, 21)), el(F(1, 2), 0, F(-1, 6)))}            # a = sqrt21/21, b = (3 - sqrt21)/6
# k = 4, 6 in Q(sqrt6): b = smaller root of (9-k)^2 b^2 + k(9-k) b^2 - 2*9 b + 1 - k = 0 => 9(9-k) b^2 - 18 b + (1-k) = 0
import math
for k in (4, 6):
    Aq = F(9 * (9 - k)); Bq = F(-18); Cq = F(1 - k)
    disc = Bq * Bq - 4 * Aq * Cq; t2 = disc / 6
    tn, td = math.isqrt(t2.numerator), math.isqrt(t2.denominator); assert tn * tn == t2.numerator and td * td == t2.denominator
    t = F(tn, td)
    b = el(-Bq / (2 * Aq), -t / (2 * Aq)); a = scal(F(1, k), sub(el(1), scal(9 - k, b)))
    SOL[k] = (a, b)
for k, (a, b) in SOL.items():
    s1 = add(scal(k, a), scal(9 - k, b)); s2 = sub(add(scal(k, mul(a, a)), scal(9 - k, mul(b, b))), add(el(1), scal(2, b)))
    assert s1 == el(1) and s2 == el(0), (k, s1, s2); assert sign(sub(a, b)) > 0
pts, cls = [], []
for j in range(8): pts.append(([el(1) if i == j else el(0) for i in range(8)], el(0))); cls.append('V%d' % j)
for k, (a, b) in sorted(SOL.items()):
    for S in itertools.combinations(range(9), k):
        lam = [a if i in S else b for i in range(9)]
        mu = [add(lam[i], scal(F(1, 8), lam[8])) for i in range(8)]; s = scal(F(3, 4), lam[8])
        tag = 'k%d_%s' % (k, ''.join(map(str, S)))
        pts.append((mu, s)); cls.append('P' + tag); pts.append((mu, scal(-1, s))); cls.append('M' + tag)
seen = {}; P, C = [], []
for (mu, s), c in zip(pts, cls):
    key = (tuple(mu), s)
    if key in seen: continue
    seen[key] = 1; P.append((mu, s)); C.append(c)
n = len(P)
def d2(i, j):
    (m1, s1), (m2, s2) = P[i], P[j]; acc = el(0)
    for u, v in zip(m1, m2): d = sub(u, v); acc = add(acc, mul(d, d))
    ds = sub(s1, s2); return add(scal(F(1, 2), acc), mul(ds, ds))
unit, far = [], []
for i in range(n):
    for j in range(i + 1, n):
        sg = sign(sub(d2(i, j), el(1)))
        if sg == 0: unit.append((i, j))
        elif sg > 0: far.append((i, j))
json.dump({'n': n, 'classes': C, 'points': [[[to_str(u) for u in mu], to_str(s)] for mu, s in P], 'unit': unit, 'far': far,
           'note': 'coordinates over basis (1, sqrt6, sqrt21, sqrt126); V = indices 0..7'},
          open(__file__.rsplit('/', 1)[0] + '/poolF.json', 'w'))
print(json.dumps({'n': n, 'unit': len(unit), 'far': len(far), 'ks': sorted(SOL)}))
