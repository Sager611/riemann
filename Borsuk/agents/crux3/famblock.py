#!/usr/bin/env python3
"""famblock.py (agent crux3): CEGAR for a set-dependent FINITE FAMILY of central simplex fans on one Open4 configuration.
Adversary (continuous, SLSQP; generalises ub38's dich38.py): for the family F = {V_1..V_N} find points a_i, b_i (one pair per fan) with
|a_i − b_i| ≥ 1 in one closed cell k_i of V_i, all points in Ω (ball and contacts), minimising t = max over the other pairs of
|.|² − 1; t ≤ 0 ⇒ a diameter-1 set blocks every member.  Cell assignments sampled at random; starts from random points and from the
previous blocking set.  Answer to a blocking set X: add the best central fan for X (min over rotations of its max same-cell distance).
Starts from the two pole fans (ub38).  Numerical.  Usage: famblock.py BODY.json ROUNDS TRIES SEED OUT.json"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
B = json.load(open(sys.argv[1])); ROUNDS, TRIES, seed, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed); P = np.array(B['P'], float); r = float(np.mean((P ** 2).sum(1)))
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def pole(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
F = [pole(1), pole(-1)]
import os
if os.environ.get('FAMILY_JSON'): F = [np.array(V) for V in json.load(open(os.environ['FAMILY_JSON']))['family']]
TB2 = float(os.environ.get('TBLOCK', '1.0')) ** 2      # margin version: far pairs only need distance >= TBLOCK
def block(F, X0=None):
    N = len(F); NP = 2 * N; best = (np.inf, None)
    def pt(z, i): return z[4 * i:4 * i + 4]
    for tr in range(TRIES):
        ks = rng.integers(0, 5, N)
        cs = []
        for i in range(NP):        # slack 2e-4 so that blocking sets can be made exact (points strictly inside)
            cs.append({'type': 'ineq', 'fun': (lambda z, i=i: r * (1 - 2e-4) - (pt(z, i) ** 2).sum())})
            for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - 2e-4 - ((pt(z, i) - p) ** 2).sum())})
        for f in range(N):
            V = F[f]; k = ks[f]
            for i in (2 * f, 2 * f + 1):
                for j in range(5):
                    if j != k: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, V=V, k=k, j=j: pt(z, i) @ (V[k] - V[j]))})
            cs.append({'type': 'ineq', 'fun': (lambda z, f=f: ((pt(z, 2 * f) - pt(z, 2 * f + 1)) ** 2).sum() - TB2)})
        for i, j in itertools.combinations(range(NP), 2):
            if j == i + 1 and i % 2 == 0: continue
            cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[4 * NP] - ((pt(z, i) - pt(z, j)) ** 2).sum() + 1)})
        if X0 is not None and tr % 3 == 0 and len(X0) >= NP - 2:
            z0 = np.r_[np.vstack([X0[:NP - 2], rng.normal(size=(2, 4)) * 0.35]).ravel()[:4 * NP], 0.3]
            # re-assign the old pairs' cells to where they are now
            for f in range(N - 1): ks[f] = int(np.argmax(F[f] @ X0[2 * f]))
        else:
            z0 = np.r_[rng.normal(size=4 * NP) * 0.35, 0.5]
        res = minimize(lambda z: z[4 * NP], z0, jac=lambda z: np.r_[np.zeros(4 * NP), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        z = res.x; viol = min(c['fun'](z) for c in cs)
        if viol > -1e-8 and z[4 * NP] < best[0]: best = (z[4 * NP], z[:4 * NP].reshape(NP, 4).copy())
        if best[0] < -0.01: break
    return best
def best_fan(X, nrot=4000):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
    def val(V):
        cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((D2 * same).max()))
    Mx = rng.normal(size=(nrot, 4, 4)); Qs, Rs = np.linalg.qr(Mx); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    vals = np.array([val(V5 @ h.T) for h in H]); i0 = int(np.argmin(vals)); iu = np.triu_indices(4, 1)
    def f(w):
        A = np.zeros((4, 4)); A[iu] = w; return val(V5 @ (expm(A - A.T) @ H[i0]).T)
    res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 800, 'xatol': 1e-6, 'fatol': 1e-7})
    A = np.zeros((4, 4)); A[iu] = res.x; Vb = V5 @ (expm(A - A.T) @ H[i0]).T
    return Vb, val(Vb)
log = []; X = None
for rd in range(ROUNDS):
    tval, Xn = block(F, X)
    rec = {'round': rd, 'family': len(F), 'min_t': None if Xn is None else round(float(tval), 4)}
    if Xn is None or tval > 0:
        rec['verdict'] = 'no blocking set found (min t > 0)'; log.append(rec); print(json.dumps(rec), flush=True); break
    X = Xn; Xall = np.vstack([P, X]); V, v = best_fan(Xall); rec['best_fan_value'] = round(v, 4); rec['blocking_set'] = X.tolist(); rec['family_before'] = len(F)
    F.append(V); log.append(rec); print(json.dumps({k: rec[k] for k in rec if k != 'blocking_set'}), flush=True)
    json.dump({'body': sys.argv[1], 'r': r, 'log': log, 'family': [V.tolist() for V in F]}, open(OUT, 'w'))
json.dump({'body': sys.argv[1], 'r': r, 'log': log, 'family': [V.tolist() for V in F]}, open(OUT, 'w'))
