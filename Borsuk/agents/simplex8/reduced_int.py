#!/usr/bin/env python3
"""simplex8: grid check of Phi_int (integer box bound N_I = max_k min(k t, (8-k) d)); also reports the max of
Phi_int over pairs with sup-distance >= r0 from p* = (1/4,1/4,1/4,1/4), and min ratio -Phi/|d|_inf."""
import numpy as np, json, sys
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
K = int(sys.argv[1]) if len(sys.argv) > 1 else 161
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.6, int(1.2 * K))
TT, DD = np.meshgrid(ts, ds, indexing='ij'); TT = TT.ravel(); DD = DD.ravel()
ok = (DD >= (1 - TT) / 9) & (A(TT) - 2 * DD >= 0)
T, D = TT[ok], DD[ok]
NI = np.max([np.minimum(k * T, (8 - k) * D) for k in range(1, 8)], axis=0)
N = np.minimum(np.sqrt(2 * (A(T) - 2 * D)), NI)
dist1 = np.maximum(np.abs(T - 0.25), np.abs(D - 0.25))
mx = -9; arg = None; worst_ratio = 1e9; mx_far = -9
for i in range(len(T)):
    row = 18 * (np.minimum(T * N[i], D[i] * N) + np.minimum(T[i] * N, D * N[i])) - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * D[i] - 18 * D + 2
    j = int(np.argmax(row))
    if row[j] > mx: mx = row[j]; arg = (T[i], D[i], T[j], D[j])
    dd = np.maximum(dist1[i], dist1)
    nz = dd > 1e-12
    if nz.any():
        rr = (-row[nz] / dd[nz]).min(); worst_ratio = min(worst_ratio, rr)
        far = dd >= 0.03
        if far.any(): mx_far = max(mx_far, row[far].max())
print(json.dumps({'K': K, 'max': float(mx), 'at': [round(float(v), 4) for v in arg], 'min(-Phi/|d|)': float(worst_ratio), 'max_far(|d|>=0.03)': float(mx_far)}))
