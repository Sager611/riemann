#!/usr/bin/env python3
"""cex4: discrete (CSP/SAT) blocking adversary for a family of central simplex fans (open3b's Lemma FF).
For each fan: candidate bad pairs (x, y) in one closed cell, both in Omega_3 and in the shell |.| >= rho(T), |x - y| >= T
(sampled: NS points per cell, all far pairs, subsample NC per fan).  SAT: pick one candidate per fan, all cross distances
<= 1 + DELTA (and to the contacts <= 1).  SAT model -> continuous repair (penalty L-BFGS from the chosen pairs, exact
constraints) -> verified blocking configuration.  UNSAT -> no blocking among the candidates (evidence, not proof).
Usage: block_csp.py FAMILY.npy T NS NC DELTA SEED OUT"""
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
from scipy.optimize import minimize
FAM, T, NS, NC, DELTA, SEED, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
F = np.load(FAM); M = len(F)
UF = F if F.shape[1:] == (5, 4) else np.array([V5 @ q.T for q in F]); rho = np.sqrt(T * T - 5 * R2 / 9) - 2 * R / 3
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
cands = []                                   # per fan: array (n, 2, 4)
for m in range(M):
    u = UF[m]; out = []
    for k in range(5):
        pts = []
        while sum(len(p) for p in pts) < NS:
            d = u[k] + rng.normal(scale=0.9, size=(4 * NS, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
            d = d[np.argmax(d @ u.T, 1) == k]
            r = rng.uniform(rho, R, size=len(d)) ** 0.25 * R / R ** 0.25 if False else rho + (R - rho) * np.sqrt(rng.uniform(size=len(d)))
            P = d * r[:, None]; P = P[(d2(P, CT) <= 1).all(1)]; pts.append(P)
        P = np.vstack(pts)[:NS]; II, JJ = [], []
        for s0 in range(0, len(P), 500):
            D = d2(P[s0:s0 + 500], P); a, b = np.nonzero((D >= T * T) & (D <= 1 + 1e-12)); a = a + s0; keep = a < b; II.append(a[keep]); JJ.append(b[keep])
        I = np.concatenate(II); J = np.concatenate(JJ)
        if len(I): sel = rng.choice(len(I), min(len(I), NC), replace=False); out.append(np.stack([P[I[sel]], P[J[sel]]], 1))
    cands.append(np.vstack(out) if out else np.zeros((0, 2, 4)))
sizes = [len(c) for c in cands]
if min(sizes) == 0: print(json.dumps({'fan_without_candidates': True, 'sizes': sizes})); sys.exit()
# SAT
S = Cadical153(); off = np.cumsum([0] + sizes); var = lambda m, i: int(off[m] + i + 1)
for m in range(M): S.add_clause([var(m, i) for i in range(sizes[m])])
lim = (1 + DELTA) ** 2; ncl = 0
for m in range(M):
    A = cands[m].reshape(-1, 4)
    for m2 in range(m + 1, M):
        B = cands[m2].reshape(-1, 4); D = d2(A, B) > lim
        bad = D.reshape(sizes[m], 2, sizes[m2], 2).any(axis=(1, 3)); I, J = np.nonzero(bad)
        for i, j in zip(I, J): S.add_clause([-var(m, i), -var(m2, j)])
        ncl += len(I)
res = S.solve(); info = {'M': M, 'T': T, 'rho': round(rho, 4), 'cands': sizes[:5], 'conflict_clauses': ncl, 'sat': bool(res), 'sec_sat': round(time.time() - t0, 1)}
if res:
    mod = S.get_model(); ch = [next(i for i in range(sizes[m]) if mod[var(m, i) - 1] > 0) for m in range(M)]
    X = np.array([cands[m][ch[m], 0] for m in range(M)]); Y = np.array([cands[m][ch[m], 1] for m in range(M)])
    W = [np.array([[UF[m][k] - UF[m][j] for j in range(5) if j != k] for k in range(5)]) for m in range(M)]
    def pen(z):
        P = z.reshape(2 * M, 4); A = np.vstack([CT, P]); f = 0.0
        D = d2(A, A); f += (np.triu(np.maximum(D - 1 + 1e-7, 0), 1) ** 2).sum(); f += (np.maximum((A * A).sum(1) - R2 + 1e-9, 0) ** 2).sum()
        f += (np.maximum(T * T + 1e-6 - ((P[:M] - P[M:]) ** 2).sum(1), 0) ** 2).sum()
        for m in range(M):
            hx = W[m] @ P[m]; hy = W[m] @ P[M + m]; f += min((np.minimum(hx[k], 1e-9) - 1e-9) @ (np.minimum(hx[k], 1e-9) - 1e-9) + (np.minimum(hy[k], 1e-9) - 1e-9) @ (np.minimum(hy[k], 1e-9) - 1e-9) for k in range(5))
        return f
    r = minimize(pen, np.vstack([X, Y]).ravel(), method='L-BFGS-B', options={'maxiter': 20000})
    P = r.x.reshape(2 * M, 4); A = np.vstack([CT, P])
    ok = d2(A, A).max() <= 1 + 1e-12 and (A * A).sum(1).max() <= R2 + 1e-12 and (((P[:M] - P[M:]) ** 2).sum(1) >= T * T).all()
    cok = all(any((W[m][k] @ P[m] >= 0).all() and (W[m][k] @ P[M + m] >= 0).all() for k in range(5)) for m in range(M))
    info.update({'repair_penalty': float(r.fun), 'verified_blocking': bool(ok and cok), 'maxd': float(np.sqrt(d2(A, A).max()))})
    if ok and cok: np.save(OUT + '_block.npy', A)
info['sec'] = round(time.time() - t0, 1); print(json.dumps(info))
