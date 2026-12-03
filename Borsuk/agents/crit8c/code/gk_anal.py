#!/usr/bin/env python3
"""Analyse a g_k solution: far graph F (ip <= -t + tol), coincidences, alpha/omega, ip spectrum."""
import sys, json, itertools, numpy as np
U = np.load(sys.argv[1]); t = float(sys.argv[2]); tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7
n, d = U.shape; G = U @ U.T
iu, ju = np.triu_indices(n, 1); ip = G[iu, ju]
print('n', n, 'd', d, 'rank', np.linalg.matrix_rank(U, 1e-8))
print('ip sorted (unique-ish):', np.unique(np.round(ip, 6))[:40])
print('max ip (coincidence check):', ip.max(), ' #pairs ip>0.999:', int(np.sum(ip > 0.999)))
F = np.zeros((n, n), bool); F[iu[ip <= -t + tol], ju[ip <= -t + tol]] = True; F |= F.T
print('far edges', int(F.sum() // 2), 'degrees', sorted(F.sum(1)))
print('#pairs with |ip + t| < 1e-6 (tight):', int(np.sum(np.abs(ip + t) < 1e-6)))
# alpha, omega by brute force bitsets
nb = [sum(1 << j for j in range(n) if F[i, j]) for i in range(n)]
full = (1 << n) - 1
def maxset(adjc):
    best = [0]
    def rec(c, s):
        if s + bin(c).count('1') <= best[0]: return
        if not c: best[0] = max(best[0], s); return
        v = (c & -c).bit_length() - 1
        rec(c & adjc[v], s + 1); rec(c & ~(1 << v), s)
    rec(full, 0); return best[0]
non = [full & ~nb[i] & ~(1 << i) for i in range(n)]
print('alpha(F)', maxset(non), 'omega(F)', maxset(nb))
np.save(sys.argv[1].replace('.npy', '_F.npy'), F)
