#!/usr/bin/env python3
"""crux_adv4h.py - adversary for the facet-cap rule with the contact 3-space at distance h from the circumcentre (agent crux).
Contacts p_i = (q_i, h), |q_i|^2 = rho = r - h^2 (circumball B(0, sqrt r)), edges <= 1, weights of the projection o' >= LMIN
(o' = (0, h) in conv q). Frame: K in {z <= 1/2}. Rule: CAP {z <= C}, CYL_i {z >= C} cap Voronoi(q_i) (in the 3-space).
The adversary also chooses h in [-HMAX, HMAX] and r in [R0, R1].  Pair x, y in one cell; all listed points pairwise <= 1
(except x-y), in the circumball.  Usage: crux_adv4h.py R0 R1 HLO HHI C NSTART SEED PART (PART 0 = cap, 1 = cylinder of q_1)"""
import sys, json, numpy as np
from scipy.optimize import minimize
R0, R1, HLO, HHI, C, NS, seed, PART = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]); HMAX = max(abs(HLO), abs(HHI))
LMIN = 1e-4; rng = np.random.default_rng(seed); iu = np.triu_indices(4, 1)
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
def unpack(z): return z[:12].reshape(4, 3), z[12:16], z[16], z[17], z[18:22], z[22:26]   # Q, lam, h, r, x, y
def eqf(z):
    Q, lam, h, r, x, y = unpack(z)
    return np.r_[np.sum(Q ** 2, 1) - (r - h * h), lam @ Q, np.sum(lam) - 1]
def ineqf(z):
    Q, lam, h, r, x, y = unpack(z); P = np.c_[Q, np.full(4, h)]
    out = [lam - LMIN, 1 - np.sum((Q[:, None] - Q[None]) ** 2, 2)[iu], [HHI - h, h - HLO, r - R0, R1 - r]]
    for v in (x, y):
        out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [0.5 - v[3]]]
        if PART == 0: out += [[C - v[3]]]
        else: out += [[v[3] - C], [(Q[0] - Q[j]) @ v[:3] for j in (1, 2, 3)]]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])
def tetq(q):
    D = np.zeros((4, 4))
    for k, (a, b) in enumerate([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]): D[a, b] = D[b, a] = q[k]
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G)
    if w[1] <= 1e-9: return None, None
    X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0)); A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2)
    c = np.linalg.solve(A, b); X = X - c; Qr, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return X @ Qr, float(np.mean(np.sum(X ** 2, 1)))
cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
best = (-1, None)
for st in range(NS):
    for _ in range(100000):
        sv = rng.dirichlet(np.ones(6)) * rng.uniform(0, 0.25) * (rng.uniform() < 0.9)
        Q, rho = tetq(1 - sv)
        if Q is None: continue
        h = rng.uniform(HLO, HHI); r = rho + h * h
        if not (R0 <= r <= R1): continue
        A = np.vstack([Q.T, np.ones(4)]); lam = np.linalg.solve(A, np.r_[0, 0, 0, 1.0])
        if np.any(lam < LMIN): continue
        V = np.c_[rng.uniform(-0.6, 0.6, (20000, 3)), rng.uniform(-0.65, 0.5, 20000)]; P = np.c_[Q, np.full(4, h)]
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1) & (V[:, 3] <= 0.5)
        ok &= (V[:, 3] <= C) if PART == 0 else ((V[:, 3] >= C) & np.all(V[:, :3] @ (Q[0] - Q[1:]).T >= 0, 1))
        idx = np.flatnonzero(ok)
        if len(idx) >= 2: break
    i, j = rng.choice(idx, 2, replace=False)
    z0 = np.r_[Q.ravel(), lam, h, r, V[i], V[j]]
    res = minimize(lambda z: -np.sum((unpack(z)[4] - unpack(z)[5]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 800, 'ftol': 1e-12})
    z = res.x; viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
Q, lam, h, r, x, y = unpack(best[1])
print(json.dumps({'R0': R0, 'R1': R1, 'HLO': HLO, 'HHI': HHI, 'C': C, 'part': PART, 'best': round(float(best[0]), 6), 'h': round(float(h), 4), 'r': round(float(r), 5),
                  'edges': [round(float(v), 4) for v in sorted(np.sqrt(np.sum((Q[:, None] - Q[None]) ** 2, 2))[iu])], 'lam': [round(float(v), 4) for v in lam]}))
