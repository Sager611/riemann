"""LP test: degree-6 Delsarte certificate tolerating m close partners per point.
Inner products: [t, s1] (ordinary pairs, g <= 0), (s1, s0] (at most m per point, g <= M), with s0 = cos phi0(theta).
Certificate: g(1) + 6 g(t) + m M < 0, d_k >= 0.  Reports, for each theta and m, the largest angle alpha = arccos s1
for which a certificate exists (bisection on s1 in [t, s0]).  Usage: lp_mclose.py DEG M THETA..."""
import sys, json, numpy as np
from scipy.optimize import linprog
DEG, MM = int(sys.argv[1]), int(sys.argv[2])
def G(k, x):
    th = np.arccos(np.clip(x, -1, 1)); sn = np.sin(th)
    return np.where(np.abs(sn) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(sn) < 1e-12, 1, sn)))
def cert(t, s1, s0):
    xs = np.linspace(t, s1, 1500); zs = np.linspace(s1, s0, 800)
    # variables: d_1..d_DEG, M
    A1 = np.c_[np.array([[G(k, x) for k in range(1, DEG + 1)] for x in xs]), np.zeros(len(xs))]
    A2 = np.c_[np.array([[G(k, z) for k in range(1, DEG + 1)] for z in zs]), -np.ones(len(zs))]
    row = np.r_[[G(k, 1.0) + 6 * G(k, t) for k in range(1, DEG + 1)], MM]
    r = linprog(np.zeros(DEG + 1), A_ub=np.vstack([A1, A2, row]), b_ub=np.r_[-1e-6 * np.ones(len(xs)), np.zeros(len(zs)), -1.0], bounds=[(0, None)] * (DEG + 1), method='highs')
    return r.status == 0
for TH in map(float, sys.argv[3:]):
    t = np.cos(np.radians(TH)); sn = np.sqrt(1 - t * t)
    s0 = np.cos(2 * np.arctan(sn * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t))) if t > -0.5 else 0.999
    lo, hi = t + 1e-3, s0
    if not cert(t, lo, s0): print(json.dumps({'theta': TH, 'm': MM, 'alpha': None})); continue
    if cert(t, hi, s0): print(json.dumps({'theta': TH, 'm': MM, 'alpha': 'any (<= phi0)', 'phi0': round(float(np.degrees(np.arccos(s0))), 2)})); continue
    for i in range(12):
        mid = (lo + hi) / 2
        if cert(t, mid, s0): lo = mid
        else: hi = mid
    print(json.dumps({'theta': TH, 'm': MM, 'phi0': round(float(np.degrees(np.arccos(s0))), 2), 'alpha_close': round(float(np.degrees(np.arccos(lo))), 2)}), flush=True)
