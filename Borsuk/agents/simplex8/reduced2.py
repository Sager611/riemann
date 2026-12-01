#!/usr/bin/env python3
"""simplex8: refined reduced inequality: -<w,w'> <= min(t'N, delta N') + min(t N', delta' N).
Phi2 = 18[min(t'N, dN') + min(tN', d'N)] + 2 - 16tt' - 2t - 2t' - 18(d+d') <= 0 ?"""
import numpy as np, json, sys
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
def Nmax(t, d):
    v = 2 * (A(t) - 2 * d)
    if v < 0: return -1.0
    return min(np.sqrt(v), 8 * t * d / (t + d) if t + d > 0 else 0.0)
K = int(sys.argv[1]) if len(sys.argv) > 1 else 201
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.6, int(1.2 * K))
pts = np.array([(t, d) for t in ts for d in ds if d >= (1 - t) / 9 and Nmax(t, d) >= 0])
T = pts[:, 0]; D = pts[:, 1]; NM = np.array([Nmax(t, d) for t, d in pts])
mx = -9; arg = None; cnt_pos = 0
for i in range(len(pts)):
    row = 18 * (np.minimum(T * NM[i], D[i] * NM) + np.minimum(T[i] * NM, D * NM[i])) + 2 - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * (D[i] + D)
    j = int(np.argmax(row)); cnt_pos += int((row > 1e-9).sum())
    if row[j] > mx: mx = row[j]; arg = (pts[i].tolist(), pts[j].tolist(), NM[i], NM[j])
print(json.dumps({'grid_max_Phi2': mx, 'at': arg, 'positive_pairs': cnt_pos}))
