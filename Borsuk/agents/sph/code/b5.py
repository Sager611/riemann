"""Theorem B5 certificates: refined close-point bound (Lemma 7') + bounded degree-6 LP (N >= 16).
For each t-interval [tb, ta] (decreasing rationals): find tau1 (grid step H) such that for all t in [tb, ta] and all
tau = tan(phi/2) in (0, tau1] one of
  (i)  c2 < (1+2t)/(3+2t),          c2 = t^2 tau^2/(1-t^2)
  (ii) v > 1 and F1 * F2 > R,       F1 = (G-1)/(G+1), G = 1/(1+2t), v = (1-c2)/c2 - G, F2 = (v-1)/(v+1),
                                    R = (cos phi - t^2)/(1-t^2), cos phi = (1-tau^2)/(1+tau^2)
holds (checked exactly on tau-cells [k H, (k+1) H] with corner bounds: (i) at (tb, tau_hi); (ii) as
F1(ta) * F2(tb, tau_hi) > R(ta, tau_lo), v(tb, tau_hi) > 1).  Then the min angle of a 6-critical configuration is
>= 2 arctan(tau1), so distinct inner products are <= s = (1 - tau1^2)/(1 + tau1^2); then the LP (d0 = 1, NMAX = 16).
Usage: b5.py DEG H t_0 t_1 ...   (output out/thmB5_certs.json)"""
import sys, json, os, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
DEG = int(sys.argv[1]); H = Fr(sys.argv[2]); TS = [Fr(x) for x in sys.argv[3:]]; NMAX = 16
OUT = os.environ.get('CERT_OUT', 'Borsuk/agents/sph/out/thmB5_certs.json')
def c2(t, tau): return t * t * tau * tau / (1 - t * t)
def cond_i(t, tau): return c2(t, tau) < (1 + 2 * t) / (3 + 2 * t)
def F1(t): G = 1 / (1 + 2 * t); return (G - 1) / (G + 1)
def vv(t, tau): x = c2(t, tau); return (1 - x) / x - 1 / (1 + 2 * t)
def R(t, tau): cp = (1 - tau * tau) / (1 + tau * tau); return (cp - t * t) / (1 - t * t)
def cell_ok(tb, ta, lo, hi):
    if cond_i(tb, hi): return 'i'
    v = vv(tb, hi)
    if v > 1 and F1(ta) * (v - 1) / (v + 1) > R(ta, lo): return 'ii'
    return None
def tau1_for(tb, ta):
    k = 0
    while True:
        lo, hi = k * H, (k + 1) * H
        if cell_ok(tb, ta, lo, hi) is None: return lo
        k += 1
def Gf(k, x):
    th = np.arccos(np.clip(x, -1, 1)); sn = np.sin(th)
    return np.where(np.abs(sn) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(sn) < 1e-12, 1, sn)))
U = [[Fr(1)], [Fr(0), Fr(2)]]
for k in range(2, DEG + 1):
    a = [Fr(0)] + [2 * c for c in U[k - 1]]; b = U[k - 2] + [Fr(0)] * (len(a) - len(U[k - 2])); U.append([x - y for x, y in zip(a, b)])
from math import comb
def ev(c, x):
    r = Fr(0)
    for a in reversed(c): r = r * x + a
    return r
def bern(c, lo, hi):
    n = len(c) - 1; w = hi - lo; q = [Fr(0)] * (n + 1)
    for i, a in enumerate(c):
        if a:
            for j in range(i + 1): q[j] += a * comb(i, j) * lo ** (i - j) * w ** j
    return [sum(Fr(comb(j, k), comb(n, k)) * q[k] for k in range(j + 1)) for j in range(n + 1)]
def neg_on(c, lo, hi, depth=0):
    b = bern(c, lo, hi)
    if max(b) < 0: return True
    if b[0] >= 0 or b[-1] >= 0 or depth >= 16: return False
    m = (lo + hi) / 2; return neg_on(c, lo, m, depth + 1) and neg_on(c, m, hi, depth + 1)
out = []
for i in range(len(TS) - 1):
    ta, tb = TS[i], TS[i + 1]; tau1 = tau1_for(tb, ta); s = (1 - tau1 * tau1) / (1 + tau1 * tau1)
    phi1 = float(np.degrees(2 * np.arctan(float(tau1))))
    xs = np.linspace(float(tb), float(s), 2500); ys = np.linspace(float(tb), float(ta), 60)
    A1 = np.array([[Gf(k, x) for k in range(1, DEG + 1)] for x in xs]); A2 = np.array([[1.0 + 6 * Gf(k, y) for k in range(1, DEG + 1)] for y in ys])
    r = linprog(np.zeros(DEG), A_ub=np.vstack([A1, A2]), b_ub=np.r_[(-1e-4 - 1) * np.ones(len(xs)), (NMAX - 0.05 - 7) * np.ones(len(ys))], bounds=[(0, None)] * DEG, method='highs')
    if r.status != 0: print(json.dumps({'tb': str(tb), 'ta': str(ta), 'phi1': phi1, 'lp': int(r.status)}), flush=True); break
    d = [Fr(max(x, 0)).limit_denominator(10 ** 9) for x in r.x]
    cc = [Fr(0)] * (DEG + 1); cc[0] = Fr(1)
    for k in range(1, DEG + 1):
        for j, u in enumerate(U[k]): cc[j] += d[k - 1] * u / (k + 1)
    C1 = neg_on(cc, tb, s); h = [6 * a for a in cc]; h[0] += ev(cc, Fr(1)) - NMAX; C2 = neg_on(h, tb, ta)
    rec = {'tb': str(tb), 'ta': str(ta), 'tau1': str(tau1), 'H': str(H), 'phi1_deg': round(phi1, 4), 'C1': C1, 'C2': C2, 'd0': '1', 'd': [str(x) for x in d]}
    out.append(rec); print(json.dumps({k: v for k, v in rec.items() if k != 'd'}), flush=True)
    if not (C1 and C2): break
json.dump(out, open(OUT, 'w'))
