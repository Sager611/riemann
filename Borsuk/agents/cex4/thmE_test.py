#!/usr/bin/env python3
"""cex4 Theorem E test: for a finite X (diam <= 1), search a virtual edge (p, q) with |p-q| = 1, X within distance 1 of
p and q, and a ball B(c, R), R^2 = |c-p|^2 = |c-q|^2 in (1/4, 1/2], containing every x outside B5 = B(m, 1/2) (open).
If found (and no point of X outside B5 lies in the plane c + span(p-c, q-c)), colour: B5 -> 5, others by the quarter of the
projection to (span(p-c, q-c))^perp; verify the colouring is proper on G(X) (pairs at distance 1 +- tol).
Usage: thmE_test.py FILE.npy|GEN:... NSTART SEED [TOL]"""
import sys, json, numpy as np
from scipy.optimize import minimize
spec, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); TOL = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-7
rng = np.random.default_rng(seed)
X = np.load(spec); X = X - X.mean(0)
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); diam = D.max(); X = X / diam; D = D / diam
N = len(X); iu = np.triu_indices(N, 1); E = [(i, j) for i, j in zip(*iu) if abs(D[i, j] - 1) < TOL]
def unpack(z): return z[:4], z[4:8], z[8:12]
def pen(z):
    p, q, c = unpack(z); m = (p + q) / 2; R2 = 0.5 * (((p - c) ** 2).sum() + ((q - c) ** 2).sum())
    v = [(((p - q) ** 2).sum() - 1) ** 2, (((p - c) ** 2).sum() - ((q - c) ** 2).sum()) ** 2, max(0, R2 - 0.5) ** 2, max(0, 0.2501 - R2) ** 2]
    dp = ((X - p) ** 2).sum(1); dq = ((X - q) ** 2).sum(1); dc = ((X - c) ** 2).sum(1); dm = ((X - m) ** 2).sum(1)
    v.append((np.maximum(0, dp - 1 + 1e-6) ** 2).sum() + (np.maximum(0, dq - 1 + 1e-6) ** 2).sum())
    v.append((np.minimum(np.maximum(0, dc - R2 + 1e-6), np.maximum(0, dm - 0.25 + 1e-6)) ** 2).sum())
    return sum(v)
best = (np.inf, None)
for s in range(NS):
    i, j = E[rng.integers(len(E))] if E else rng.choice(N, 2, replace=False)
    u = X[j] - X[i]; u /= np.linalg.norm(u); mid = (X[i] + X[j]) / 2
    off = rng.normal(size=4); off -= (off @ u) * u; off *= rng.uniform(0, 0.3) / max(np.linalg.norm(off), 1e-9)
    p0 = mid - u / 2 + off; q0 = mid + u / 2 + off; c0 = X.mean(0) + 0.1 * rng.normal(size=4)
    res = minimize(pen, np.r_[p0, q0, c0], method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-20, 'gtol': 1e-14})
    if res.fun < best[0]: best = (res.fun, res.x)
    if best[0] < 1e-14: break
p, q, c = unpack(best[1]); m = (p + q) / 2
out = {'file': spec, 'N': N, 'E': len(E), 'penalty': float(best[0])}
if best[0] < 1e-12:
    B = np.linalg.qr(np.c_[p - c, q - c])[0]; Pi = np.eye(4) - B @ B.T
    pr = (X - c) @ Pi.T; dm = ((X - m) ** 2).sum(1); in5 = dm < 0.25
    # orthonormal basis of the 2-plane Pi
    U = np.linalg.svd(Pi)[0][:, :2]; a = pr @ U; nrm = np.linalg.norm(a, axis=1)
    degenerate = int(((~in5) & (nrm < 1e-9)).sum())
    best_ok = None
    for phi0 in np.linspace(0, np.pi / 2, 37)[:-1]:
        ang = (np.arctan2(a[:, 1], a[:, 0]) - phi0) % (2 * np.pi); col = np.where(in5, 4, (ang // (np.pi / 2)).astype(int))
        bad = sum(col[i] == col[j] for i, j in E)
        if best_ok is None or bad < best_ok[0]: best_ok = (bad, phi0)
    out.update({'R2': round(float(((p - c) ** 2).sum()), 5), 'B5': int(in5.sum()), 'degenerate': degenerate, 'monochromatic_edges': int(best_ok[0])})
print(json.dumps(out))
