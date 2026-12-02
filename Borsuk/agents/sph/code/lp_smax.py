"""For theta, find the largest s such that the degree-6 Delsarte certificate (lp_cert.py) exists on [t, s].
Compare with s(theta) = cos phi0(theta).  Usage: lp_smax.py DEG THETA..."""
import sys, json, numpy as np
from scipy.optimize import linprog
DEG = int(sys.argv[1]); EPS = 1e-6
def G(k, x):
    th = np.arccos(np.clip(x, -1, 1)); s = np.sin(th)
    return np.where(np.abs(s) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(s) < 1e-12, 1, s)))
def cert(t, s, deg=6.0):
    xs = np.linspace(t, s, 3000)
    A = np.array([[G(k, x) for k in range(1, DEG + 1)] for x in xs])
    row = np.array([[G(k, 1.0) + deg * G(k, t) for k in range(1, DEG + 1)]])
    r = linprog(np.zeros(DEG), A_ub=np.vstack([A, row]), b_ub=np.r_[-EPS * np.ones(len(xs)), -1.0], bounds=[(0, None)] * DEG, method='highs')
    return r.status == 0
for TH in map(float, sys.argv[2:]):
    t = np.cos(np.radians(TH)); sn = np.sqrt(1 - t * t)
    s0 = np.cos(2 * np.arctan(sn * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t)))
    lo, hi = t + 1e-3, 0.99
    if not cert(t, lo): print(json.dumps({'theta': TH, 'smax': None})); continue
    for i in range(14):
        mid = (lo + hi) / 2
        if cert(t, mid): lo = mid
        else: hi = mid
    print(json.dumps({'theta': TH, 's_phi0': round(float(s0), 4), 'phi0': round(float(np.degrees(np.arccos(s0))), 2), 'smax_cert': round(lo, 4), 'min_angle_needed': round(float(np.degrees(np.arccos(lo))), 2)}), flush=True)
