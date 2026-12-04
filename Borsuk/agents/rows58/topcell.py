#!/usr/bin/env python3
"""rows58 TOP: numerical falsifier for P7Cell_n(r): n+1 contacts p_i on the sphere |p| = sqrt(r), pairwise <= 1,
0 = sum lam_i p_i with lam_i > 0 (lam = softmax(mu)); contact cell Z_0 = {x : |x-p_0| <= |x-p_j|, |x-p_j| <= 1 for all j}
(no ball constraint, as in Settle4.P7Cell). Maximise |x-y|^2 over (P, mu, x, y) by SLSQP with analytic Jacobians,
from perturbed regular starts with two-level cell points.  Usage: topcell.py n r STARTS SEED [eps] [save]"""
import sys, json, math
import numpy as np
from scipy.optimize import minimize

n, r, NS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
eps0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.05
save = sys.argv[6] if len(sys.argv) > 6 else None
N = n + 1
rng = np.random.default_rng(seed)
E = np.eye(N) - 1.0 / N
U, s, Vt = np.linalg.svd(E)
V0 = U[:, :n] * s[:n]
V0 /= np.linalg.norm(V0[0])
nP = N * n; NV = nP + N + 2 * n
iu = np.triu_indices(N, 1); NE = len(iu[0])
def unpack(z):
    return z[:nP].reshape(N, n), z[nP:nP + N], z[nP + N:nP + N + n], z[nP + N + n:]
def lam_of(mu):
    e = np.exp(mu - mu.max()); return e / e.sum()
def ix_P(i): return slice(i * n, (i + 1) * n)
IX = slice(nP + N, nP + N + n); IY = slice(nP + N + n, NV)
def cons(z):
    P, mu, x, y = unpack(z)
    D = ((P[:, None] - P[None]) ** 2).sum(-1)
    out = [1 - D[iu]]
    for w in (x, y):
        d = ((w - P) ** 2).sum(1)
        out.append(1 - d); out.append(d[1:] - d[0])
    return np.concatenate(out)
def cons_jac(z):
    P, mu, x, y = unpack(z)
    J = np.zeros((NE + 2 * (N + n), NV)); row = 0
    for a, b in zip(*iu):
        g = 2 * (P[a] - P[b]); J[row, ix_P(a)] = -g; J[row, ix_P(b)] = g; row += 1
    for w, IW in ((x, IX), (y, IY)):
        for j in range(N):
            g = 2 * (w - P[j]); J[row, IW] = -g; J[row, ix_P(j)] = g; row += 1
        for j in range(1, N):
            J[row, IW] = 2 * (P[0] - P[j]); J[row, ix_P(j)] = -2 * (w - P[j]); J[row, ix_P(0)] = 2 * (w - P[0]); row += 1
    return J
def eqc(z):
    P, mu, x, y = unpack(z); lam = lam_of(mu)
    return np.concatenate([(P ** 2).sum(1) - r, lam @ P])
def eqc_jac(z):
    P, mu, x, y = unpack(z); lam = lam_of(mu); c = lam @ P
    J = np.zeros((N + n, NV))
    for i in range(N): J[i, ix_P(i)] = 2 * P[i]
    for i in range(N):
        for k in range(n): J[N + k, i * n + k] = lam[i]
        J[N:N + n, nP + i] = lam[i] * (P[i] - c)
    return J
def f(z):
    P, mu, x, y = unpack(z); return -((x - y) ** 2).sum()
def fg(z):
    P, mu, x, y = unpack(z); g = np.zeros(NV); g[IX] = -2 * (x - y); g[IY] = 2 * (x - y); return g
best = -1; bestz = None; vals = []
R = math.sqrt(r)
for st in range(NS):
    Q, _ = np.linalg.qr(rng.normal(size=(n, n)))
    eps = eps0 * rng.uniform(0.0, 1.5)
    P = (V0 @ Q.T) * R + rng.normal(size=(N, n)) * eps * R
    P = P / np.linalg.norm(P, axis=1, keepdims=True) * R
    k = rng.integers(2, N)
    others = rng.permutation(np.arange(1, N))
    S = np.r_[0, others[:k - 1]]; T = np.r_[0, others[k - 1:]]
    def two(Sx):
        lam = np.full(N, -1.0 / 6); lam[Sx] = 1.0 / 3; lam += (1 - lam.sum()) / N
        return lam
    x0 = two(S) @ P + rng.normal(size=n) * 0.02; y0 = two(T) @ P + rng.normal(size=n) * 0.02
    z0 = np.r_[P.ravel(), rng.normal(size=N) * 0.05, x0, y0]
    res = minimize(f, z0, jac=fg, method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': cons, 'jac': cons_jac}, {'type': 'eq', 'fun': eqc, 'jac': eqc_jac}],
                   options={'maxiter': 2000, 'ftol': 1e-15})
    z = res.x
    if cons(z).min() >= -1e-9 and np.abs(eqc(z)).max() <= 1e-9:
        v = -f(z); vals.append(v)
        if v > best: best, bestz = v, z.copy()
out = {'n': n, 'r': r, 'starts': NS, 'feasible': len(vals), 'max_cell_diam2': best,
       'top5': sorted([round(v, 6) for v in vals])[-5:]}
if bestz is not None:
    P, mu, x, y = unpack(bestz)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    out['edges_min_max'] = [round(float(D[iu].min()), 5), round(float(D[iu].max()), 5)]
    out['lam_min_max'] = [round(float(lam_of(mu).min()), 5), round(float(lam_of(mu).max()), 5)]
    if save: np.save(save, bestz)
print(json.dumps(out), flush=True)
