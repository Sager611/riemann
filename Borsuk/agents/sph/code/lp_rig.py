"""Rigorous degree-6 Delsarte certificates (exact rational arithmetic).
For an interval t in [tb, ta] (tb < ta < 0, -1/2 < tb) let s = s(tb), where s(t) = (1 - T2)/(1 + T2),
T2 = (1 - t^2)(1 + 2t)/(t^2 (3 + 2t))  (s(t) = cos phi0(t), decreasing in t; rational for rational t).
Certificate: rationals d_k >= 0 (k = 1..DEG), g(x) = sum_k d_k U_k(x)/(k+1) with
   (C1) g(x) < 0 on [tb, s]          (C2) g(1) + 6 g(x) < 0 on [tb, ta].
Then no finite Y in S^3 has all distinct inner products in [t, s(t)] (some t in [tb, ta]) and minimum degree >= 6 at t.
Checks: Bernstein coefficients on the interval, exact, with de Casteljau subdivision.
Usage: lp_rig.py DEG t_0 t_1 ... t_m   (decreasing rationals as decimal strings; intervals [t_{i+1}, t_i])"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
import os
DEG = int(sys.argv[1]); TS = [Fr(x) for x in sys.argv[2:]]
SFIX = Fr(os.environ['S_FIXED']) if os.environ.get('S_FIXED') else None
OUT = os.environ.get('CERT_OUT', 'Borsuk/agents/sph/out/lp_rig_certs.json')
NMAX = int(os.environ['NMAX']) if os.environ.get('NMAX') else None   # with d0 = 1: N <= g(1) + 6 g(t) < NMAX contradicts N >= NMAX
def s_of(t):
    if SFIX is not None: return SFIX
    T2 = (1 - t * t) * (1 + 2 * t) / (t * t * (3 + 2 * t)); return (1 - T2) / (1 + T2)
def Gf(k, x):
    th = np.arccos(np.clip(x, -1, 1)); sn = np.sin(th)
    return np.where(np.abs(sn) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(sn) < 1e-12, 1, sn)))
U = [[Fr(1)], [Fr(0), Fr(2)]]
for k in range(2, DEG + 1):
    a = [Fr(0)] + [2 * c for c in U[k - 1]]; b = U[k - 2] + [Fr(0)] * (len(a) - len(U[k - 2]))
    U.append([x - y for x, y in zip(a, b)])
def poly(d, d0=Fr(0)):  # monomial coefficients of g
    c = [Fr(0)] * (DEG + 1); c[0] = d0
    for k in range(1, DEG + 1):
        for i, u in enumerate(U[k]): c[i] += d[k - 1] * u / (k + 1)
    return c
def ev(c, x): 
    r = Fr(0)
    for a in reversed(c): r = r * x + a
    return r
def bern(c, lo, hi):  # Bernstein coefficients of p(lo + (hi-lo) u), u in [0,1]
    n = len(c) - 1; w = hi - lo
    # shift/scale: q(u) = p(lo + w u)
    q = [Fr(0)] * (n + 1)
    from math import comb
    for i, a in enumerate(c):
        if a == 0: continue
        for j in range(i + 1): q[j] += a * comb(i, j) * lo ** (i - j) * w ** j
    return [sum(Fr(comb(j, k), comb(n, k)) * q[k] for k in range(j + 1)) for j in range(n + 1)]
def neg_on(c, lo, hi, depth=0):
    b = bern(c, lo, hi)
    if max(b) < 0: return True
    if b[0] >= 0 or b[-1] >= 0 or depth > 14: return False
    mid = (lo + hi) / 2; return neg_on(c, lo, mid, depth + 1) and neg_on(c, mid, hi, depth + 1)
out = []
for i in range(len(TS) - 1):
    ta, tb = TS[i], TS[i + 1]; s = s_of(tb)
    xs = np.linspace(float(tb), float(s), 2500); ys = np.linspace(float(tb), float(ta), 60)
    A1 = np.array([[Gf(k, x) for k in range(1, DEG + 1)] for x in xs])
    A2 = np.array([[1.0 + 6 * Gf(k, y) for k in range(1, DEG + 1)] for y in ys])
    if NMAX is None:
        r = linprog(np.zeros(DEG), A_ub=np.vstack([A1, A2]), b_ub=np.r_[-1e-4 * np.ones(len(xs)), -1.0 * np.ones(len(ys))], bounds=[(0, None)] * DEG, method='highs')
        d0 = Fr(0)
    else:  # g = 1 + sum d_k G_k: g <= -1e-4 on [tb, s] (constant 1 moved to rhs), 1 + sum d_k(1 + 6G_k(y)) + 6 <= NMAX - 0.05
        r = linprog(np.zeros(DEG), A_ub=np.vstack([A1, A2]), b_ub=np.r_[(-1e-4 - 1) * np.ones(len(xs)), (NMAX - 0.05 - 7) * np.ones(len(ys))], bounds=[(0, None)] * DEG, method='highs')
        d0 = Fr(1)
    if r.status != 0: out.append({'tb': str(tb), 'ta': str(ta), 'lp': int(r.status)}); print(json.dumps(out[-1]), flush=True); continue
    d = [Fr(max(v, 0)).limit_denominator(10 ** 9) for v in r.x]; c = poly(d, d0)
    c1 = neg_on(c, tb, s)
    h = [6 * a for a in c]; h[0] += ev(c, Fr(1)) - (NMAX if NMAX is not None else 0)
    c2 = neg_on(h, tb, ta)
    rec = {'tb': str(tb), 'ta': str(ta), 's': float(s), 'C1': c1, 'C2': c2, 'g1': float(ev(c, Fr(1))), 'd0': str(d0), 'd': [str(x) for x in d]}
    out.append(rec); print(json.dumps({k: v for k, v in rec.items() if k != 'd'}), flush=True)
json.dump(out, open(OUT, 'w'))
