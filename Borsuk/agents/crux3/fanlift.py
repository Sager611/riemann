#!/usr/bin/env python3
"""fanlift.py (agent crux3): adversary for CF0₄ at a fixed configuration — maximise t_CF(X) = min over rotations Q of the max same-cell
distance of X under the rotated central simplex fan, keeping X admissible (all distances ≤ 1, points in Ω, contacts fixed).
Iteration: near-optimal rotations R* (Haar sample + Nelder–Mead), their witness pairs (same-cell pairs within 0.002 of the rotation's
max); SLSQP step (trust region) maximising s with |x_i − x_j| ≥ s on all witness pairs, witness points kept in their cells, all distances
≤ 1, points strictly inside Ω.  Numerical.  Usage: fanlift.py SET(.json|.npy) BODY.json ITERS SEED OUT.npy"""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
fn, bj, ITERS, seed, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
X = np.load(fn)[:, :4] if fn.endswith('.npy') else np.array([[float(Fr(c)) for c in p] for p in json.load(open(fn))['points']])
B = json.load(open(bj)); P = np.array(B['P'], float); r = float(np.mean((P ** 2).sum(1))); rng = np.random.default_rng(seed)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
def mval(X, V):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((D2 * same).max()))
def tcf(X, keep=None, nh=4000):
    Hs = haar(nh) if keep is None else np.concatenate([haar(nh), keep])
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); vals = []
    for h in Hs:
        V = V5 @ h.T; cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; vals.append((D2 * same).max())
    vals = np.sqrt(np.array(vals)); order = np.argsort(vals)[:8]; out = []
    for i0 in order:
        def f(w, h0=Hs[i0]):
            A = np.zeros((4, 4)); A[iu] = w; return mval(X, V5 @ (expm(A - A.T) @ h0).T)
        res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 400, 'xatol': 1e-6, 'fatol': 1e-7})
        A = np.zeros((4, 4)); A[iu] = res.x; out.append((res.fun, expm(A - A.T) @ Hs[i0]))
    out.sort(key=lambda z: z[0]); return out
nc = 4; log = []; keep = None
for it in range(ITERS):
    rots = tcf(X, keep); t0 = rots[0][0]; Rs = [h for v, h in rots if v <= t0 + 0.004]; keep = np.array([h for _, h in rots])
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); W = []; cellc = []
    for h in Rs:
        V = V5 @ h.T; cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; m = np.sqrt((D2 * same).max())
        I, J = np.nonzero(np.triu(same & (np.sqrt(D2) >= m - 0.002), 1))
        for i, j in zip(I, J):
            W.append((i, j)); k = cl[i]
            for p in (i, j):
                if p >= nc: cellc += [(p, V[k] - V[q]) for q in range(5) if q != k]
    W = list(set(W)); mv = [p for p in range(nc, len(X))]; idx = {p: a for a, p in enumerate(mv)}
    x0 = X[nc:].ravel(); TR = 0.01
    def unpack(z): Y = X.copy(); Y[nc:] = z[:-1].reshape(-1, 4); return Y
    cons = [{'type': 'ineq', 'fun': lambda z: TR ** 2 - ((z[:-1] - x0) ** 2).reshape(-1, 4).sum(1)}]
    cons.append({'type': 'ineq', 'fun': lambda z: r * (1 - 1e-6) - (z[:-1].reshape(-1, 4) ** 2).sum(1)})
    for p in P: cons.append({'type': 'ineq', 'fun': (lambda z, p=p: 1 - 1e-9 - ((z[:-1].reshape(-1, 4) - p) ** 2).sum(1))})
    near = np.argwhere(np.triu(D2 >= 0.92, 1))
    near = [(i, j) for i, j in near if j >= nc]
    cons.append({'type': 'ineq', 'fun': lambda z: np.array([1 - ((unpack(z)[i] - unpack(z)[j]) ** 2).sum() for i, j in near]) if near else np.ones(1)})
    cons.append({'type': 'ineq', 'fun': lambda z: np.array([((unpack(z)[i] - unpack(z)[j]) ** 2).sum() - z[-1] for i, j in W])})
    if cellc: cons.append({'type': 'ineq', 'fun': lambda z: np.array([unpack(z)[p] @ d for p, d in cellc])})
    z0 = np.r_[x0, t0 ** 2 - 1e-6]
    res = minimize(lambda z: -z[-1], z0, constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    Y = unpack(res.x); Dy = np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1))
    ok = Dy.max() <= 1 + 1e-9 and ((Y[nc:] ** 2).sum(1) < r).all() and all((((Y[nc:] - p) ** 2).sum(1) <= 1 + 1e-9).all() for p in P)
    if ok: X = Y
    log.append({'it': it, 't_CF': round(t0, 5), 'near_opt_rotations': len(Rs), 'witness_pairs': len(W), 'step_ok': bool(ok)}); print(json.dumps(log[-1]), flush=True)
    np.save(OUT, X)
print(json.dumps({'final_t_CF': round(tcf(X, keep)[0][0], 5), 'n': len(X)}), flush=True)
