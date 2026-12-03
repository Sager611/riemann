"""cexslack.py (agent sep4): slacks of a saved counterexample: far pairs (d - T), non-far pairs (T - d), admissibility (1 - d, r - |x|^2,
1 - |x - p_a|), PLE4 slab/cap classification (beta - |t|, |t| - beta) and cell margins.  Usage: cexslack.py CEX.npy T BETA"""
import sys
import numpy as np
X = np.load(sys.argv[1]); T = float(sys.argv[2]); beta = float(sys.argv[3]); P = X[:4]; r = float((P[0] ** 2).sum()); N = np.linalg.svd(P)[2][3]
n = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(2), 0)); iu = np.triu_indices(n, 1); d = D[iu]
print('far pairs min d - T:', (d[d >= T] - T).min(), ' non-far max d (< T): T - d =', (T - d[d < T]).min(), ' 1 - diam:', 1 - d.max())
print('r - |x|^2 (non-contacts) min:', (r - (X[4:] ** 2).sum(1)).min())
t = np.abs(X[4:] @ N); print('min | |t| - beta |:', np.abs(t - beta).min())
G = X[4:] @ P.T; s = np.sort(G, 1); print('min cell margin (best - second <x,p_a>):', (s[:, -1] - s[:, -2]).min())
