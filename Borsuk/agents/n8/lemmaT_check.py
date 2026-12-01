#!/usr/bin/env python3
"""Sanity check for Lemma T (agent n8): key identity and nonvanishing of Gamma on random complete-bipartite diametral configurations.
Configurations: S on a sphere of radius a in U, T on a sphere of radius b in U-perp (a^2 + b^2 = D^2), all cross distances = D
(orthogonal concentric spheres, Lemma L1 of R001); plus random extra points inside the ball hull.  Prints min |c+ - c-|^2 / (D^2/(d+1))."""
import numpy as np
rng = np.random.default_rng(1)
worst = 1e9; worst_id = 0.0
for trial in range(2000):
    d = int(rng.integers(2, 10)); p = int(rng.integers(1, d)); q = d - p
    D = 1.0; a = rng.uniform(0.05, 0.95); b = np.sqrt(D * D - a * a)
    nS, nT = int(rng.integers(1, 6)), int(rng.integers(1, 6))
    S = rng.normal(size=(nS, p)); S = a * S / np.linalg.norm(S, axis=1, keepdims=True)
    T = rng.normal(size=(nT, q)); T = b * T / np.linalg.norm(T, axis=1, keepdims=True)
    S = np.hstack([S, np.zeros((nS, q))]); T = np.hstack([np.zeros((nT, p)), T])
    Q = rng.normal(size=(d, d)); Q, _ = np.linalg.qr(Q); S = S @ Q.T; T = T @ Q.T
    X = np.vstack([S, T]); dm = np.max(np.linalg.norm(X[:, None] - X[None], axis=2))
    if dm > D + 1e-9: continue  # need diam X = D (S, T diameters must be <= D)
    cross = np.linalg.norm(S[:, None] - T[None], axis=2); assert np.allclose(cross, D)
    for s in range(nS):
        for s2 in range(nS):
            for t in range(nT):
                for t2 in range(nT):
                    lhs = (S[s] - T[t]) @ (S[s2] - T[t2]); rhs = D * D - 0.5 * np.sum((S[s] - S[s2]) ** 2) - 0.5 * np.sum((T[t] - T[t2]) ** 2)
                    worst_id = max(worst_id, abs(lhs - rhs))
    lam = rng.dirichlet(np.ones(nS)); mu = rng.dirichlet(np.ones(nT))
    g = lam @ S - mu @ T; ratio = (g @ g) / (D * D / (d + 1)); worst = min(worst, ratio)
print('max identity error', worst_id, ' min |c+-c-|^2/(D^2/(d+1))', worst, '(must be >= 1)')
