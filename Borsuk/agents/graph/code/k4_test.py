#!/usr/bin/env python3
"""Test target K4 on a graph H (numerical): look for a configuration X in R^k (k large) with |x_i - x_j| = 1 on E(H), <= 1 elsewhere,
and pos(J - D) <= P (at most P positive eigenvalues).  Objective: edge/non-edge penalties + sum_{i > P} max(lambda_i(J-D), 0)^2.
If the objective reaches ~0, K4 (alpha <= 3 => chi <= pos(J-D)) fails for this configuration when chi(H) > P.
Usage: k4_test.py N S(comma) P k STARTS SEED"""
import sys, numpy as np
from scipy.optimize import minimize
N = int(sys.argv[1]); S = [int(s) for s in sys.argv[2].split(',')]; P = int(sys.argv[3]); k = int(sys.argv[4]); ST = int(sys.argv[5])
rng = np.random.default_rng(int(sys.argv[6]))
SS = set(S) | {N - s for s in S}
A = np.array([[1.0 if (j - i) % N in SS else 0.0 for j in range(N)] for i in range(N)])
iu = np.triu_indices(N, 1); isE = A[iu] > 0
def f(z):
    X = z.reshape(N, k); G = X @ X.T; sq = np.diag(G); D = sq[:, None] + sq[None, :] - 2 * G
    R = D - 1; Rp = np.where(A > 0, R, np.maximum(R, 0)); np.fill_diagonal(Rp, 0)
    val = (Rp ** 2).sum() / 2
    gD = Rp.copy()                      # d val / d D_ij (symmetric, counted once per unordered pair via /2*2)
    M = 1 - D; w, V = np.linalg.eigh(M)
    pos = w[::-1][P:]                   # eigenvalues beyond the P largest
    Vp = V[:, ::-1][:, P:]
    exc = np.maximum(pos, 0)
    val += (exc ** 2).sum()
    gM = (Vp * (2 * exc)) @ Vp.T        # d/dM of sum exc^2
    gD += -gM
    # D_ij = sq_i + sq_j - 2 G_ij ; dval/dX = sum_ij gD_ij * dD_ij/dX
    g = 2 * (np.diag(gD.sum(1)) - gD) @ X * 2
    return val, g.ravel()
best = (np.inf, None)
for s in range(ST):
    z0 = rng.normal(size=N * k) * rng.uniform(0.1, 0.6)
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-14, 'ftol': 1e-16})
    if r.fun < best[0]: best = (r.fun, r.x)
X = best[1].reshape(N, k); G = X @ X.T; sq = np.diag(G); D = sq[:, None] + sq[None, :] - 2 * G
ev = np.sort(np.linalg.eigvalsh(1 - D))[::-1]
print('best', best[0], 'eig(J-D) top 9:', np.round(ev[:9], 4), 'min nonedge D', round(float(D[iu][~isE].min()), 4), 'max |edge D - 1|', float(np.abs(D[iu][isE] - 1).max()))
