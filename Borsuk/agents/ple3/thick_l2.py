r"""thick_l2.py - (NUMERICAL) largest thickening delta for which L2'(delta) holds: a point x of Omega_3(r) in the delta-thickened cell k
(|u_x-p_k|^2 <= |u_x-p_j|^2 + delta) is never T-far from an exterior point z (|b_z| <= beta) of the closed cell k.  Uses the reduction
max |x-z|^2 = max_{u,v} |u-v|^2 + (s(u) + min(beta, s(v)))^2 (opposite b's).  Grid over (u, v) + polish.  usage: thick_l2.py r A B [beta] [h]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3]); beta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.25
h = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01; T2 = 0.998001; R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]
g = np.arange(-R, R + h, h); U = np.array([(a, b) for a in g for b in g])
def s2(U):
    v = r - (U ** 2).sum(1)
    for p in P: v = np.minimum(v, 1 - ((U - p) ** 2).sum(1))
    return v
S2 = s2(U); U = U[S2 >= 0]; S = np.sqrt(np.maximum(s2(U), 0))
d = ((U[:, None, :] - P[None]) ** 2).sum(2); dmin = d.min(1)
for k in range(3):
    zc = d[:, k] <= dmin + 1e-12           # z in closed cell k
    Uz, Sz = U[zc], np.minimum(S[zc], beta)
    exc = d[:, k] - dmin                    # x in delta-thickened cell k iff exc <= delta
    # for each x: max over z of |u-v|^2 + (s(u)+sz)^2
    best = np.empty(len(U))
    for i0 in range(0, len(U), 500):
        D = ((U[i0:i0+500, None, :] - Uz[None]) ** 2).sum(2) + (S[i0:i0+500, None] + Sz[None]) ** 2
        best[i0:i0+500] = D.max(1)
    order = np.argsort(exc)
    run = np.maximum.accumulate(best[order])
    bad = np.flatnonzero(run >= T2)
    dl = exc[order][bad[0]] if len(bad) else float('inf')
    print(f'r={r} A={A} B={B} cell {k}: closed-cell max {best[exc <= 1e-12].max():.5f}; L2\'(delta) fails first at delta ~ {dl:.4f} (grid h={h})')
