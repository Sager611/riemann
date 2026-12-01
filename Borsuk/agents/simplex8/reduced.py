#!/usr/bin/env python3
"""simplex8: test the reduced (t, delta, N) inequality.  Point = c + t(e0-c) + w (barycentric), w transverse (w_0=0, sum 0),
cell: max w <= t; delta = -min w; N = sum w^+ = sum w^-.  Main case delta >= (1-t)/9.
Constraints: N <= 8 t delta/(t+delta), N^2 <= 2 (A(t) - 2 delta), A(t) = (10 - 2t - 8t^2)/9.
Claim: Phi = 18(t N' + t' N) + 2 - 16 t t' - 2t - 2t' - 18(delta + delta') <= 0."""
import numpy as np, json
from scipy.optimize import minimize
rng = np.random.default_rng(1)
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
def Nmax(t, d):
    v = 2 * (A(t) - 2 * d)
    if v < 0: return -1.0
    return min(np.sqrt(v), 8 * t * d / (t + d) if t + d > 0 else 0.0)
def Phi(z):
    t, d, tp, dp = z
    return 18 * (t * Nmax(tp, dp) + tp * Nmax(t, d)) + 2 - 16 * t * tp - 2 * t - 2 * tp - 18 * (d + dp)
best = (-9, None)
# grid
ts = np.linspace(0, 1, 201); ds = np.linspace(0, 0.6, 241)
pts = [(t, d) for t in ts for d in ds if d >= (1 - t) / 9 and Nmax(t, d) >= 0]
pts = np.array(pts)
print('feasible grid points', len(pts))
# for each pair compute Phi vectorised
T = pts[:, 0]; D = pts[:, 1]
NM = np.array([Nmax(t, d) for t, d in pts])
# Phi(i,j) = 18(T_i NM_j + T_j NM_i) + 2 - 16 T_i T_j - 2T_i - 2T_j - 18(D_i + D_j)
mx = -9; arg = None
for i in range(0, len(pts)):
    row = 18 * (T[i] * NM + T * NM[i]) + 2 - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * (D[i] + D)
    j = int(np.argmax(row))
    if row[j] > mx: mx = row[j]; arg = (pts[i].tolist(), pts[j].tolist())
print(json.dumps({'grid_max_Phi': mx, 'at': arg}))
