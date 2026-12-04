#!/usr/bin/env python3
r"""jung8 K8-straddling pool P3: V + two-level points of Delta+, Delta- and of the 8 symmetric rotated simplices
Dk = (V \ {v_k}) ∪ {b+_k, b-_k},  b±_k = (mu = (1/28)1 + (5/7) e_k, s = ±1/2)  (unit regular 8-simplices, rational).
Two-level points (k = 1..8 high coordinates, k = 1 = vertices) exact in Q(sqrt6, sqrt21) (qk.py); kept iff in W
(|x - v_j| <= 1 for all j, exact).  Unit / far pairs: float screen + exact check of every pair with |d^2 - 1| < 1e-7.
Writes pool3.json (points exact, unit pairs, far pairs).  Usage: pool3.py"""
import json, itertools, sys, math, time
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from qk import el, add, sub, mul, scal, sign, to_float, to_str
t0 = time.time()
SOL = {2: (el(F(2, 3)), el(F(-1, 21))), 5: (el(F(1, 3)), el(F(-1, 6))), 8: (el(F(1, 6)), el(F(-1, 3))),
       3: (el(0, 0, F(1, 9)), el(F(1, 6), 0, F(-1, 18))), 7: (el(0, 0, F(1, 21)), el(F(1, 2), 0, F(-1, 6))), 1: (el(1), el(0))}
for k in (4, 6):
    Aq = F(9 * (9 - k)); Bq = F(-18); Cq = F(1 - k); disc = Bq * Bq - 4 * Aq * Cq; t2 = disc / 6
    tn, td = math.isqrt(t2.numerator), math.isqrt(t2.denominator); t = F(tn, td)
    b = el(-Bq / (2 * Aq), -t / (2 * Aq)); a = scal(F(1, k), sub(el(1), scal(9 - k, b))); SOL[k] = (a, b)
def vtx_mu(i): return [el(1) if j == i else el(0) for j in range(8)]
def simplex(kind, k=None):
    """list of 9 vertices (mu, s) in exact form"""
    Vs = [(vtx_mu(i), el(0)) for i in range(8)]
    if kind == 'P': return Vs + [([el(F(1, 8))] * 8, el(F(3, 4)))]
    if kind == 'M': return Vs + [([el(F(1, 8))] * 8, el(F(-3, 4)))]
    mb = [el(F(1, 28)) if j != k else el(F(3, 4)) for j in range(8)]
    return [Vs[i] for i in range(8) if i != k] + [(mb, el(F(1, 2))), (mb, el(F(-1, 2)))]
def inW(mu, s):
    m2 = el(0)
    for u in mu: m2 = add(m2, mul(u, u))
    for j in range(8):
        # |x - v_j|^2 = (|mu|^2 - 2 mu_j + 1)/2 + s^2 <= 1
        val = add(scal(F(1, 2), add(sub(m2, scal(2, mu[j])), el(1))), mul(s, s))
        if sign(sub(val, el(1))) > 0: return False
    return True
pts, cls, seen = [], [], set()
def addpt(mu, s, tag):
    key = (tuple(mu), s)
    if key in seen: return
    seen.add(key); pts.append((mu, s)); cls.append(tag)
for i in range(8): addpt(vtx_mu(i), el(0), 'V%d' % i)
sims = [('P', None), ('M', None)] + [('D', k) for k in range(8)]
for kind, kk in sims:
    D = simplex(kind, kk)
    for k, (a, b) in sorted(SOL.items()):
        for S in itertools.combinations(range(9), k):
            lam = [a if i in S else b for i in range(9)]
            mu = [el(0)] * 8; s = el(0)
            for i in range(9):
                mu = [add(mu[j], mul(lam[i], D[i][0][j])) for j in range(8)]; s = add(s, mul(lam[i], D[i][1]))
            if inW(mu, s): addpt(mu, s, '%s%s_k%d_%s' % (kind, '' if kk is None else kk, k, ''.join(map(str, S))))
n = len(pts)
Xf = np.array([[to_float(u) for u in mu] + [to_float(s)] for mu, s in pts])
Y = np.c_[Xf[:, :8] / np.sqrt(2), Xf[:, 8]]
print(json.dumps({'points': n, 'sec_gen': round(time.time() - t0)}), flush=True)
def d2exact(i, j):
    (m1, s1), (m2, s2) = pts[i], pts[j]; acc = el(0)
    for u, v in zip(m1, m2): d = sub(u, v); acc = add(acc, mul(d, d))
    ds = sub(s1, s2); return add(scal(F(1, 2), acc), mul(ds, ds))
unit, far = [], []
B = 400
for i0 in range(0, n, B):
    D2 = ((Y[i0:i0 + B, None, :] - Y[None, :, :]) ** 2).sum(-1)
    for ii in range(D2.shape[0]):
        i = i0 + ii; row = D2[ii]
        js = np.arange(i + 1, n)
        r = row[i + 1:]
        far.extend((i, int(j)) for j in js[r > 1 + 1e-7])
        for j in js[np.abs(r - 1) <= 1e-7]:
            sg = sign(sub(d2exact(i, int(j)), el(1)))
            if sg == 0: unit.append((i, int(j)))
            elif sg > 0: far.append((i, int(j)))
json.dump({'n': n, 'classes': cls, 'points': [[[to_str(u) for u in mu], to_str(s)] for mu, s in pts], 'unit': unit, 'far': far},
          open(__file__.rsplit('/', 1)[0] + '/pool3.json', 'w'))
print(json.dumps({'n': n, 'unit': len(unit), 'far': len(far), 'sec': round(time.time() - t0)}))
