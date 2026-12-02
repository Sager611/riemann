#!/usr/bin/env python3
"""cex4: exhaustive-sampling check of a stuck continuum-blocking state: for a final X and good rotations Q, can ANY admissible
addition (one point z, or a pair z, z') create a pair at distance >= T inside one closed Q-cell?  Samples NZ admissible points
(circumsphere-heavy) and tests single additions (z with x in X) and pair additions (z, z' both new).
Usage: stuck_check.py X.npy T NQ NZ SEED"""
import sys, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

X = np.load(sys.argv[1]); T = float(sys.argv[2]); NQ, NZ = int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
R2 = 1 / 3; R = np.sqrt(R2); s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
rho = np.sqrt(T * T - 5 * R2 / 9) - 2 * R / 3
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
n2 = (X * X).sum(1); DX = n2[:, None] + n2[None] - 2 * X @ X.T; I, J = np.nonzero(np.triu(DX >= T * T - 1e-12, 1))
Z = []
while sum(len(z) for z in Z) < NZ:
    d = rng.normal(size=(20000, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = np.where(rng.uniform(size=len(d)) < 0.7, R, rho + (R - rho) * rng.uniform(size=len(d)) ** 0.5); P = d * r[:, None]
    ok = np.ones(len(P), bool)
    for s in range(0, len(X), 200): ok &= (d2(P, X[s:s + 200]) <= 1 + 1e-12).all(1)
    Z.append(P[ok])
Z = np.vstack(Z)[:NZ]; print('admissible sample', len(Z))
good = 0; single = 0; pair = 0
while good < NQ:
    Q = _haar4(rng); U = V5 @ Q.T
    S = X @ U.T; inc = S >= S.max(1, keepdims=True) - 1e-12
    if len(I) and (inc[I] & inc[J]).any(): continue           # bad already
    good += 1; cz = (Z @ U.T).argmax(1); cx = (X @ U.T).argmax(1)
    hit1 = False
    for k in range(5):
        A = Z[cz == k]; B = X[inc[:, k]]
        if len(A) and len(B) and (d2(A, B) >= T * T).any(): hit1 = True; break
    hit2 = False
    if not hit1:
        for k in range(5):
            A = Z[cz == k]
            for s in range(0, len(A), 1000):
                if (d2(A[s:s + 1000], A) >= T * T).any(): hit2 = True; break
            if hit2: break
    single += hit1; pair += hit2
print('good rotations tested %d: blockable by one admissible point %d, by an admissible new pair %d, not blockable (sample) %d' % (good, single, pair, good - single - pair))
