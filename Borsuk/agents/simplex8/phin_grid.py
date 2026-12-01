#!/usr/bin/env python3
"""simplex8: grid max of the reduced function Phi_n for dimension n (N = n+1 barycentric coordinates).
Phi_n = 2(n+1) X + 2 - 2n t t' - 2(t+t') - 2(n+1)(d+d'),  X = min(t'N, dN') + min(tN', d'N),
N = min(sqrt(n (A_n(t) - 2d)/4), max_{k=1..n-1} min(k t, (n-k) d)),  A_n(t) = (n + 2 - 2t - n t^2)/(n+1).
Domain: 0<=t<=1, d >= (1-t)/(n+1), 2d <= A_n(t).  |lam-mu|^2 <= 2 + Phi_n/(n+1) in the main case."""
import numpy as np, json, sys
n = int(sys.argv[1]); K = int(sys.argv[2]) if len(sys.argv) > 2 else 161
An = lambda t: (n + 2 - 2 * t - n * t * t) / (n + 1)
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.75, int(1.5 * K))
TT, DD = np.meshgrid(ts, ds, indexing='ij'); TT = TT.ravel(); DD = DD.ravel()
ok = (DD >= (1 - TT) / (n + 1)) & (An(TT) - 2 * DD >= 0)
T, D = TT[ok], DD[ok]
NI = np.max([np.minimum(k * T, (n - k) * D) for k in range(1, n)], axis=0)
N = np.minimum(np.sqrt(n * (An(T) - 2 * D) / 4), NI)
mx = -9; arg = None
for i in range(len(T)):
    row = 2 * (n + 1) * (np.minimum(T * N[i], D[i] * N) + np.minimum(T[i] * N, D * N[i])) + 2 - 2 * n * T[i] * T - 2 * T[i] - 2 * T - 2 * (n + 1) * (D[i] + D)
    j = int(np.argmax(row))
    if row[j] > mx: mx = row[j]; arg = (T[i], D[i], T[j], D[j], N[i], N[j])
print(json.dumps({'n': n, 'K': K, 'max_Phi_n': float(mx), 'bound_on_|lam-mu|^2': 2 + float(mx) / (n + 1), 'bound_diam': float(np.sqrt(max(0, (2 + mx / (n + 1)) / 2))), 'at': [round(float(v), 4) for v in arg]}))
