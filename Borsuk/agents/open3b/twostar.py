"""twostar.py - contact-free 'two partial stars' at r = 1/3 (open3b adversary scan): centres p, q on the circumsphere at angle theta;
A = points of Σ(p) within 120° of q (pairs (y, −p − y) kept together only if both survive), B = points of Σ(q) within 120° of p and of
all of A.  Exact diametral pairs built structurally: (p, y), (q, z), antipodes inside A and inside B, plus p-q if theta = 120°.
E_1 estimated with closed cells on NR Haar rotations.  Usage: twostar.py NY NR thetas..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
NY, NR = int(sys.argv[1]), int(sys.argv[2]); R = 1 / np.sqrt(3); rng = np.random.default_rng(4)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
def sigma(p):
    k = np.arange(NY) + 0.5; z = 1 - 2 * k / NY; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - z * z)
    B = np.linalg.svd(p[None])[2][1:]
    U = np.c_[rr * np.cos(ph), rr * np.sin(ph), z] @ B
    Y = -p / 2 + U / 2; return Y, -p - Y
def E1(X, I, J):
    bad = np.zeros((NR, 5), bool)
    for s in range(0, NR, 50):
        S = np.einsum('pd,nkd->npk', X, DIRS[s:s + 50]); inc = S >= S.max(2, keepdims=True) - 1e-9
        for t in range(0, len(I), 2000):
            bad[s:s + 50] |= np.any(inc[:, I[t:t + 2000]] & inc[:, J[t:t + 2000]], 1)
    return bad.sum(1).mean()
def maxd2(X):
    m = 0.0
    for s in range(0, len(X), 200): m = max(m, float(c3b.dist2(X[s:s + 200], X).max()))
    return m
p = np.array([0, R, 0, 0.0])
for th in map(float, sys.argv[3:]):
    t = np.deg2rad(th); q = R * np.array([0, np.cos(t), np.sin(t), 0.0])
    Ya, Yb = sigma(p); Za, Zb = sigma(q)
    okA = (np.sum((Ya - q) ** 2, 1) <= 1 + 1e-12) & (np.sum((Yb - q) ** 2, 1) <= 1 + 1e-12)        # keep antipodal pairs whole
    A1, A2 = Ya[okA], Yb[okA]; A = np.vstack([A1, A2])
    okB = np.ones(NY, bool)
    for Zs in (Za, Zb):
        okB &= np.sum((Zs - p) ** 2, 1) <= 1 + 1e-12
        if len(A):
            for c in range(0, NY, 250): okB[c:c + 250] &= np.all(c3b.dist2(Zs[c:c + 250], A) <= 1 + 1e-12, 1)
    B1, B2 = Za[okB], Zb[okB]
    X = np.vstack([p, q, A1, A2, B1, B2]); na, nb = len(A1), len(B1)
    if th != 0 and abs(np.sum((p - q) ** 2) - 1) > 1e-12 and np.sum((p - q) ** 2) > 1: print(f'theta {th}: p, q incompatible'); continue
    iA1 = 2 + np.arange(na); iA2 = 2 + na + np.arange(na); iB1 = 2 + 2 * na + np.arange(nb); iB2 = 2 + 2 * na + nb + np.arange(nb)
    I = np.r_[np.zeros(2 * na, int), np.ones(2 * nb, int), iA1, iB1]; J = np.r_[iA1, iA2, iB1, iB2, iA2, iB2]
    if th == 0: X = X[[0] + list(range(2, 2 + 2 * na))]; I = np.r_[np.zeros(2 * na, int), np.arange(1, na + 1)]; J = np.r_[np.arange(1, 2 * na + 1), np.arange(na + 1, 2 * na + 1)]
    md = maxd2(X); d2 = np.sum((X[I] - X[J]) ** 2, 1)
    print(f'theta {th:6.1f}: kept antipodal pairs A {na}/{NY}, B {nb}/{NY}; max d^2 {md:.12f}; pair d^2 in [{d2.min():.9f}, {d2.max():.9f}]; E_1 ≈ {E1(X, I, J):.4f}', flush=True)
