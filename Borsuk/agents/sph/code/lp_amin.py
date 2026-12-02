"""Bounded degree-6 LP: for theta and a lower bound NMIN on |Y|, the smallest angle alpha such that every finite Y in S^3
with all distinct angles >= alpha, diametral angle theta and minimum degree >= 6 has |Y| < NMIN
(g = 1 + sum d_k G_k, g <= 0 on [t, cos alpha], max_{x=t} g(1) + 6 g(t) < NMIN).  Bisection on alpha.
Usage: lp_amin.py DEG NMIN THETA..."""
import sys, json, numpy as np
from scipy.optimize import linprog
DEG, NMIN = int(sys.argv[1]), float(sys.argv[2])
def G(k, x):
    th = np.arccos(np.clip(x, -1, 1)); sn = np.sin(th)
    return np.where(np.abs(sn) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(sn) < 1e-12, 1, sn)))
def ok(t, s):
    xs = np.linspace(t, s, 2000)
    A1 = np.array([[G(k, x) for k in range(1, DEG + 1)] for x in xs])
    row = np.array([[1.0 + 6 * G(k, t) for k in range(1, DEG + 1)]])
    r = linprog(np.zeros(DEG), A_ub=np.vstack([A1, row]), b_ub=np.r_[(-1e-6 - 1) * np.ones(len(xs)), NMIN - 0.05 - 7], bounds=[(0, None)] * DEG, method='highs')
    return r.status == 0
for TH in map(float, sys.argv[3:]):
    t = np.cos(np.radians(TH)); lo, hi = 0.0, 1.0   # s range: find largest s that works
    lo = t + 1e-3
    if not ok(t, lo): print(json.dumps({'theta': TH, 'NMIN': NMIN, 'alpha': None})); continue
    hi = 0.995
    if ok(t, hi): print(json.dumps({'theta': TH, 'NMIN': NMIN, 'alpha': '<= 5.7'})); continue
    for i in range(14):
        mid = (lo + hi) / 2
        if ok(t, mid): lo = mid
        else: hi = mid
    print(json.dumps({'theta': TH, 'NMIN': NMIN, 'alpha_needed': round(float(np.degrees(np.arccos(lo))), 2)}), flush=True)
