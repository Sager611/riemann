#!/usr/bin/env python3
"""simplex8: test the smooth weighted majorant of Phi2 with weights alpha(s) = (s, 1/10-s, 2/5-s, 1/2+s):
Psi_s = 18[F(p)t' + G(p)d' + F(p')t + G(p')d] - 16tt' - 2t - 2t' - 18d - 18d' + 2,
F = a1 N1 + a2 N2, G = a3 N1 + a4 N2.  Phi2 <= Psi_s.  Grid max of Psi_s over the domain."""
import numpy as np, json, sys
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
K = int(sys.argv[1]) if len(sys.argv) > 1 else 161
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.6, int(1.2 * K))
TT, DD = np.meshgrid(ts, ds, indexing='ij'); TT = TT.ravel(); DD = DD.ravel()
ok = (DD >= (1 - TT) / 9) & (A(TT) - 2 * DD >= 0)
T, D = TT[ok], DD[ok]
N1 = np.sqrt(2 * (A(T) - 2 * D)); N2 = np.where(T + D > 0, 8 * T * D / np.maximum(T + D, 1e-300), 0)
for s in [0, 0.025, 0.05, 0.075, 0.1]:
    a1, a2, a3, a4 = s, 0.1 - s, 0.4 - s, 0.5 + s
    F = a1 * N1 + a2 * N2; G = a3 * N1 + a4 * N2
    mx = -9; arg = None
    for i in range(len(T)):
        row = 18 * (F[i] * T + G[i] * D + F * T[i] + G * D[i]) - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * D[i] - 18 * D + 2
        j = int(np.argmax(row))
        if row[j] > mx: mx = row[j]; arg = (round(T[i], 4), round(D[i], 4), round(T[j], 4), round(D[j], 4))
    print(json.dumps({'s': s, 'max': round(float(mx), 6), 'at': arg}))
