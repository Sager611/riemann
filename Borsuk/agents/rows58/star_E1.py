#!/usr/bin/env python3
"""rows58: E_1 of the full contact star X_0 = {p_0} u Sigma_0 at r = 1/3 in R^n (numerical, exact per sample).
Sigma_0 = {x : |x|^2 = 1/3, <x,p_0> = -1/6} (radius 1/2, centre -p_0/2; contains the other two contacts p_1, p_2).
Unit pairs: (p_0, x), x in Sigma_0; (x, -p_0 - x) inside Sigma_0.  Fan fixed, p_0 = d/sqrt3 with d uniform.
 A: the cell of p_0 contains a direction at angle >= 120 deg from d  (NNLS projection)
 B: the cell of -p_0 contains an antipodal pair of Sigma_0  (max |u| over the slab polytope, vertex enumeration)
Only these cells can be bad; they differ, so E_1 = P(A) + P(B), P(good) = P(not A, not B).
Usage: star_E1.py n SAMPLES SEED"""
import sys, json, math, itertools
import numpy as np
from scipy.optimize import nnls

n, S, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = n + 1
rng = np.random.default_rng(seed)
E = np.eye(N) - 1.0 / N
U, s, Vt = np.linalg.svd(E)
V = U[:, :n] * s[:n]; V /= np.linalg.norm(V, axis=1, keepdims=True)
R = 1 / math.sqrt(3)
# vertex patterns: choose inactive index position (0..n-1) and signs for the other n-1
signs = np.array(list(itertools.product([-1.0, 1.0], repeat=n - 1)))       # (2^(n-1), n-1)
cntA = cntB = cntAB = 0; good = 0
for it in range(S):
    d = rng.normal(size=n); d /= np.linalg.norm(d)
    sc = V @ d
    kA = int(np.argmax(sc)); kB = int(np.argmax(-sc))
    # A
    A = -np.delete(V, kA, axis=0).T
    coef, _ = nnls(A, -d)
    nr = np.linalg.norm(A @ coef)
    badA = nr >= 0.5          # max angle >= 120 deg  <=>  -|proj| <= -1/2
    # B
    G = np.array([V[kB] - V[j] for j in range(N) if j != kB])        # (n, n)
    c = -R * (G @ d)                                                  # >= 0
    # orthonormal basis of d-perp
    Q, _ = np.linalg.qr(np.c_[d, rng.normal(size=(n, n - 1))])
    B = Q[:, 1:]
    Gp = G @ B                                                        # (n, n-1): constraint rows
    best = 0.0
    for drop in range(n):
        idx = [j for j in range(n) if j != drop]
        M = Gp[idx]                                                   # (n-1, n-1)
        if abs(np.linalg.det(M)) < 1e-12: continue
        Minv = np.linalg.inv(M)
        rhs = signs * c[idx][None, :]                                 # (2^(n-1), n-1)
        Y = rhs @ Minv.T                                              # solutions y
        ok = np.abs(Y @ Gp[drop]) <= c[drop] + 1e-12
        if ok.any():
            best = max(best, float((Y[ok] ** 2).sum(1).max()))
    badB = best >= 1.0
    cntA += badA; cntB += badB; cntAB += (badA and badB); good += (not badA and not badB)
out = {'n': n, 'samples': S, 'P_A(q*120)': cntA / S, 'P_B(antipodal)': cntB / S, 'E1': (cntA + cntB) / S,
       'P_good': good / S, 'P_A_and_B': cntAB / S}
print(json.dumps(out), flush=True)
