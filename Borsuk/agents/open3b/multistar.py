"""multistar.py - partial contact stars at all three contacts (open3b): A_k = {y in Sigma_k : b-angle within +-beta of phi_k}, union
with the contacts, pruned greedily to admissibility (drop points violating |y - z| <= 1, larger-conflict first).  Prints E[#bad cells]
for several (beta, phase) choices.  Usage: multistar.py"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(0); R = c3b.R; P = c3b.P
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NR = 1500; M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
def sigma(k, n, phi, beta):
    l, m = [j for j in range(3) if j != k]
    s = rng.uniform(0, 1, n); a = s[:, None] * P[l, :2] + (1 - s)[:, None] * P[m, :2]
    rho = np.sqrt(np.maximum(R * R - np.sum(a * a, 1), 0)); ang = phi + rng.uniform(-beta, beta, n)
    return np.c_[a, rho * np.cos(ang), rho * np.sin(ang)]
def prune(X):
    X = X.copy()
    while True:
        D2 = c3b.dist2(X); bad = (D2 > 1 + 1e-12).sum(1); bad[:3] = 0
        if bad.max() == 0: return X
        X = np.delete(X, int(np.argmax(bad)), 0)
def E(X, T=0.999):
    C = np.vstack([np.argmax(np.einsum('pd,nkd->npk', X, DIRS[s:s+300]), 2) for s in range(0, NR, 300)])
    D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); bad = np.zeros((NR, 5), bool)
    for s in range(0, len(I), 3000):
        same = C[:, I[s:s+3000]] == C[:, J[s:s+3000]]
        for k in range(5): bad[:, k] |= np.any(same & (C[:, I[s:s+3000]] == k), 1)
    return bad.sum(1).mean()
for beta in (np.pi, 1.5, 1.0, 0.6):
    for phase in (0.0, np.pi):
        parts = [P] + [sigma(k, 500, phase + 2 * np.pi * k / 3, beta) for k in range(3)]
        X = prune(np.vstack(parts))
        cnt = [int(np.sum(np.isclose(np.abs(c3b.dist2(X[3:], P[k:k+1])[:, 0] - 1), 0, atol=1e-9))) for k in range(3)]
        print(f'beta {beta:.2f} phase {phase:.2f}: n {len(X)} star sizes {cnt}  E(0.999) {E(X):.3f}  E(1) {E(X, 1 - 1e-9):.3f}', flush=True)

