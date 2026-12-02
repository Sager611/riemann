"""Delsarte LP bound on S^3 for a 6-critical configuration Y at diametral angle theta (90 < theta < 120):
inner products of distinct points lie in [t, s], s = cos phi0(theta), and every point has >= 6 neighbours at exactly t.
For f = sum f_k U_k(x)/(k+1) with f_0 = 1, f_k >= 0, f <= 0 on [t, s]:
   N <= f(1) + 6 f(t)   (degree-enhanced)    and   N <= f(1)  (plain).
Usage: lp_bound.py DEG THETA..."""
import sys, json, numpy as np
from scipy.optimize import linprog
DEG = int(sys.argv[1])
def G(k, x):
    th = np.arccos(np.clip(x, -1, 1)); s = np.sin(th)
    return np.where(np.abs(s) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(s) < 1e-12, 1, s)))
for TH in map(float, sys.argv[2:]):
    t = np.cos(np.radians(TH)); sn = np.sqrt(1 - t * t)
    phi0 = 2 * np.arctan(sn * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t)); s = np.cos(phi0)
    xs = np.linspace(t, s, 3000)
    A = np.array([[G(k, x) for k in range(1, DEG + 1)] for x in xs]); b = -np.ones(len(xs))  # f_0 = 1: sum_k f_k G_k(x) <= -1
    res = {}
    for name, w in (('plain', 0.0), ('deg6', 6.0)):
        c = np.array([1.0 + w * G(k, t) for k in range(1, DEG + 1)])
        r = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None)] * DEG, method='highs')
        res[name] = round(float(1 + w + r.fun), 3) if r.status == 0 else None
    print(json.dumps({'theta': TH, 'phi0': round(float(np.degrees(phi0)), 3), 's': round(float(s), 4), **res}), flush=True)
