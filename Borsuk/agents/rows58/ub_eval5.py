#!/usr/bin/env python3
"""rows58: E_T(X) for Haar-random central simplex fans in R^D (apex 0): expected number of closed cells containing a pair of
X at distance >= T, and P(no bad cell). Monte Carlo over rotations (numerical).  Usage: ub_eval5.py X.npy ROT SEED T1 [T2 ...]"""
import sys, json, numpy as np
X = np.load(sys.argv[1]); NR = int(sys.argv[2]); seed = int(sys.argv[3]); Ts = [float(a) for a in sys.argv[4:]]
rng = np.random.default_rng(seed); n, D = X.shape; N = D + 1
E = np.eye(N) - 1.0 / N; U, s, Vt = np.linalg.svd(E); V = U[:, :D] * s[:D]; V /= np.linalg.norm(V, axis=1, keepdims=True)
n2 = (X * X).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0)); iu = np.triu_indices(n, 1)
pairs = {T: (iu[0][Dm[iu] >= T - 1e-12], iu[1][Dm[iu] >= T - 1e-12]) for T in Ts}
cnt = {T: 0 for T in Ts}; good = {T: 0 for T in Ts}
for it in range(NR):
    Q, R_ = np.linalg.qr(rng.normal(size=(D, D))); Q = Q * np.sign(np.diag(R_))
    lab = np.argmax(X @ (V @ Q.T).T, axis=1)
    for T in Ts:
        a, b = pairs[T]
        same = lab[a] == lab[b]
        nb = len(np.unique(lab[a][same]))
        cnt[T] += nb; good[T] += (nb == 0)
print(json.dumps({'file': sys.argv[1], 'N': n, 'rotations': NR, 'E_T': {str(T): round(cnt[T] / NR, 4) for T in Ts},
                  'P_good': {str(T): round(good[T] / NR, 4) for T in Ts}, 'far_pairs': {str(T): int(len(pairs[T][0])) for T in Ts}}))
