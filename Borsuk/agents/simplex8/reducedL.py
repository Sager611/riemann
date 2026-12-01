#!/usr/bin/env python3
"""simplex8: Phi_L = Phi2 with N replaced by the tangent-plane majorant NL = min(L1, L2),
L1 = 5/3 - (2/3) t - 2 d (tangent of concave sqrt(2(A(t)-2d)) at (1/4,1/4)), L2 = 2(t+d) (AM-HM).
Variants: mode 'L' uses min(L1,L2); 'LS' uses min(L1,L2,sqrt(2(A-2d))) (= min(L, N1)); grid max over the domain."""
import numpy as np, json, sys
A = lambda t: (10 - 2 * t - 8 * t * t) / 9
K = int(sys.argv[1]) if len(sys.argv) > 1 else 161; mode = sys.argv[2] if len(sys.argv) > 2 else 'L'
ts = np.linspace(0, 1, K); ds = np.linspace(0, 0.6, int(1.2 * K))
TT, DD = np.meshgrid(ts, ds, indexing='ij'); TT = TT.ravel(); DD = DD.ravel()
ok = (DD >= (1 - TT) / 9) & (A(TT) - 2 * DD >= 0)
T, D = TT[ok], DD[ok]
L1 = 5 / 3 - 2 * T / 3 - 2 * D; L2 = 2 * (T + D)
NL = np.minimum(L1, L2)
if mode == 'LS': NL = np.minimum(NL, np.sqrt(2 * (A(T) - 2 * D)))
NL = np.maximum(NL, 0)
mx = -9; arg = None; npos = 0
for i in range(len(T)):
    row = 18 * (np.minimum(T * NL[i], D[i] * NL) + np.minimum(T[i] * NL, D * NL[i])) - 16 * T[i] * T - 2 * T[i] - 2 * T - 18 * D[i] - 18 * D + 2
    j = int(np.argmax(row)); npos += int((row > 1e-9).sum())
    if row[j] > mx: mx = row[j]; arg = (round(T[i], 4), round(D[i], 4), round(T[j], 4), round(D[j], 4), round(NL[i], 4), round(NL[j], 4))
print(json.dumps({'mode': mode, 'K': K, 'max': round(float(mx), 8), 'at': arg, 'npos': npos}))
