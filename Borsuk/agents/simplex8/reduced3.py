#!/usr/bin/env python3
"""simplex8: test relaxations of Phi2: C: 18 min(N u', N' u) ; M: 9(N u' + N' u) (average)."""
import numpy as np, json, sys
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
def Nmax(t, d):
    v = 2 * (A(t) - 2 * d)
    if v < 0: return -1.0
    return min(np.sqrt(v), 8 * t * d / (t + d) if t + d > 0 else 0.0)
K = int(sys.argv[1]) if len(sys.argv) > 1 else 151
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.6, int(1.2 * K))
pts = np.array([(t, d) for t in ts for d in ds if d >= (1 - t) / 9 and Nmax(t, d) >= 0])
T = pts[:, 0]; D = pts[:, 1]; NM = np.array([Nmax(t, d) for t, d in pts]); U = T + D
res = {}
for name in ('C', 'M'):
    mx = -9; arg = None
    for i in range(len(pts)):
        if name == 'C': cross = 18 * np.minimum(NM[i] * U, NM * U[i])
        else: cross = 9 * (NM[i] * U + NM * U[i])
        row = cross + 2 - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * (D[i] + D)
        j = int(np.argmax(row))
        if row[j] > mx: mx = row[j]; arg = (pts[i].tolist(), pts[j].tolist(), NM[i], NM[j])
    res[name] = (mx, arg)
print(json.dumps(res))
