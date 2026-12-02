"""Degree-6 Delsarte certificate search on S^3.  For theta, t = cos theta, s = cos phi0(theta): find d_k >= 0 (k=1..DEG) with
   g(x) = sum_k d_k U_k(x)/(k+1) <= -EPS on [t, s]   and   g(1) + 6 g(t) <= -1.
If it exists, no finite Y in S^3 has all distinct inner products in [t, s] and minimum degree >= 6 at inner product t
(sum_{x,y} g(<x,y>) >= 0 by positive definiteness, but it is <= N g(1) + 6 N g(t) < 0).
Usage: lp_cert.py DEG LO HI ITERS   (bisection on theta in [LO, HI])"""
import sys, json, numpy as np
from scipy.optimize import linprog
DEG, LO, HI, IT = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); EPS = 1e-6
def G(k, x):
    th = np.arccos(np.clip(x, -1, 1)); s = np.sin(th)
    return np.where(np.abs(s) < 1e-12, 1.0, np.sin((k + 1) * th) / ((k + 1) * np.where(np.abs(s) < 1e-12, 1, s)))
def s_of(TH):
    t = np.cos(np.radians(TH)); sn = np.sqrt(1 - t * t)
    return t, np.cos(2 * np.arctan(sn * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t)))
def cert(TH):
    t, s = s_of(TH); xs = np.linspace(t, s, 4000)
    A = np.array([[G(k, x) for k in range(1, DEG + 1)] for x in xs])
    row = np.array([[G(k, 1.0) + 6 * G(k, t) for k in range(1, DEG + 1)]])
    r = linprog(np.zeros(DEG), A_ub=np.vstack([A, row]), b_ub=np.r_[-EPS * np.ones(len(xs)), -1.0], bounds=[(0, None)] * DEG, method='highs')
    return r.status == 0, (r.x if r.status == 0 else None)
lo, hi = LO, HI
ok, _ = cert(lo); print(json.dumps({'theta': lo, 'cert': bool(ok)}), flush=True)
ok2, _ = cert(hi); print(json.dumps({'theta': hi, 'cert': bool(ok2)}), flush=True)
for i in range(IT):
    mid = (lo + hi) / 2; ok, d = cert(mid)
    print(json.dumps({'theta': round(mid, 6), 'cert': bool(ok)}), flush=True)
    if ok: lo = mid
    else: hi = mid
print(json.dumps({'DEG': DEG, 'threshold_in': [round(lo, 6), round(hi, 6)]}), flush=True)
