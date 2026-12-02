#!/usr/bin/env python3
"""cex4 R5 library: five-contact configurations and sampled beta_5 of Omega_5(P) = B(0, sqrt r) cap_i B(p_i, 1)."""
import json, time, threading, numpy as np
from scipy.optimize import minimize, brentq
from pysat.solvers import Cadical153
IU = [(i, j) for i in range(5) for j in range(i + 1, 5)]

def embed(e):
    """5 points with pairwise distances e (dict (i,j)->len or list of 10 in IU order), centred at the circumcentre."""
    D = np.zeros((5, 5))
    for k, (i, j) in enumerate(IU): D[i, j] = D[j, i] = e[k] ** 2
    J = np.eye(5) - 1 / 5; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G)
    if w.min() < -1e-9: return None, None
    X = (V * np.sqrt(np.maximum(w, 0)))[:, -4:]
    A = 2 * (X[1:] - X[0]); b = (X[1:] ** 2).sum(1) - (X[0] ** 2).sum()
    try: c = np.linalg.solve(A, b)
    except np.linalg.LinAlgError: return None, None
    X = X - c; return X, float((X[0] ** 2).sum())

def weights(P):
    return np.linalg.lstsq(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0], rcond=None)[0]

def family(s):
    return embed([1.0] * 9 + [s])

def family_r(rt):
    s0 = brentq(lambda s: family(s)[1] - rt, 0.02, 0.9999); P, r = family(s0); return P, r, s0

def admissible(P, r):
    lam = weights(P); E = [np.linalg.norm(P[i] - P[j]) for i, j in IU]
    return lam.min() > 0 and max(E) <= 1 + 1e-9 and np.abs((P ** 2).sum(1) - r).max() < 1e-9

def sample(P, r, NRAY, NSUP, rng):
    R = np.sqrt(r)
    d = rng.normal(size=(NRAY, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(NRAY, R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - r))
    S = [d * s[:, None] * (1 - 1e-12)]
    feas = lambda x: np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1)]
    sup = []
    for k in range(NSUP):
        u = rng.normal(size=4); u /= np.linalg.norm(u)
        res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
        if np.min(feas(res.x)) > -1e-10: sup.append(res.x)
    if sup: S.append(np.array(sup))
    S.append(P)
    return np.vstack(S)

def far_edges(X, thr):
    G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(len(X), 1); m = D2[iu] >= thr * thr
    return iu[0][m], iu[1][m]

def colour(n, U, V, tl):
    s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    for a, b in zip(U, V):
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if len(U): s.add_clause([var(int(U[0]), 0)]); s.add_clause([var(int(V[0]), 1)])
    timer = threading.Timer(tl, lambda: s.interrupt()); timer.start()
    ok = s.solve_limited(expect_interrupt=True); timer.cancel()
    if ok is None: s.delete(); return 'TIME', None
    if not ok: s.delete(); return 'UNSAT', None
    m = set(l for l in s.get_model() if l > 0); s.delete()
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in m) for a in range(n)])

def cegar(S, thr, rng, TL=600, B=150):
    M = len(S); t0 = time.time(); Y = list(rng.choice(M, min(300, M), replace=False))
    while time.time() - t0 < TL:
        X = S[Y]; U, V = far_edges(X, thr)
        st, col = colour(len(X), U, V, max(30, TL - (time.time() - t0)))
        if st != 'SAT': return st, X, None
        fail = []; Yset = set(int(q) for q in Y); Z = [X]; zc = list(col); Zarr = np.array(X)
        for i in rng.permutation(M):
            if int(i) in Yset: continue
            d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(np.array(zc)[d2 >= thr * thr].tolist())
            ok = [c for c in range(5) if c not in bad]
            if ok: Zarr = np.vstack([Zarr, S[i]]); zc.append(ok[0])
            else: fail.append(i)
        if not fail: return 'COL', X, (Zarr, np.array(zc))
        Y.extend(fail[:B])
    return 'TIME', S[Y], None

def bracket(S, rng, lo=0.84, hi=1.0, steps=5, TL=600):
    """bisection on thr: returns (largest UNSAT thr, smallest COL thr) found."""
    unsat, col = lo, hi + 1e-9
    st, X, _ = cegar(S, hi, rng, TL)
    if st == 'UNSAT': return hi, None, X
    a, b = lo, hi; lastX = None
    for k in range(steps):
        mid = (a + b) / 2; st, X, _ = cegar(S, mid, rng, TL)
        if st == 'UNSAT': a = mid; lastX = X
        elif st == 'COL': b = mid
        else: break
    return a, b, lastX
