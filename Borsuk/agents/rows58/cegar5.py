#!/usr/bin/env python3
"""rows58 CEGAR-t (port of cex4/cegar_t.py to R^D with K colours; default D = 5, K = 6): adversarial growth of a diameter-<=1 set X inside a fixed circumball B(0, sqrt r) (band), maximising
beta_5(X) = largest t such that the far graph F_t(X) = {pairs at distance >= t} is not 5-colourable.
Loop at target t: SAT 5-colouring c of F_t(X); kill point p in B(0, sqrt r) cap (cap_x B(x, 1)) maximising
g(p) = min_k max_{x in class k} |p - x|; add p if g(p) >= t; when F_t(X) is UNSAT raise t by DT.
Seeds (contacts, kept fixed, pin the circumball): simplex (5 contacts, regular, side sqrt(5r/2)), tet (4, side
sqrt(8r/3) <= 1 needs r <= 3/8), tri (3, side sqrt(3r) <= 1 needs r <= 1/3), tri2 (3 contacts + 2 frame points), none.
Numerical only.  Usage: cegar_t.py r SEED_TYPE t0 DT MAXPTS SEED OUT"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
r, seedtype, t, DT, MAXPTS, seed, out = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
NWARM = int(sys.argv[8]) if len(sys.argv) > 8 else 40
Dm = int(sys.argv[9]) if len(sys.argv) > 9 else 5
K = int(sys.argv[10]) if len(sys.argv) > 10 else Dm + 1
rng = np.random.default_rng(seed); R = np.sqrt(r)

def simplex_dirs(m):
    E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); B = U[:, :m - 1] * s[:m - 1]
    B /= np.linalg.norm(B, axis=1)[:, None]; return B
def seed_pts():
    Q = np.eye(Dm)
    if seedtype == 'simplex': P = simplex_dirs(Dm + 1)
    elif seedtype == 'tet': P = np.c_[simplex_dirs(4), np.zeros((4, Dm - 3))]
    elif seedtype == 'tri': P = np.c_[simplex_dirs(3), np.zeros((3, Dm - 2))]
    elif seedtype == 'none': return np.zeros((0, Dm))
    else: raise ValueError(seedtype)
    return R * P @ Q.T

def far_colour(X, t):
    N = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0))
    iu = np.triu_indices(N, 1); m = D[iu] >= t - 1e-12; E = list(zip(iu[0][m].tolist(), iu[1][m].tolist()))
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N):
        s.add_clause([v(i, c) for c in range(K)])
        for c1 in range(K):
            for c2 in range(c1 + 1, K): s.add_clause([-v(i, c1), -v(i, c2)])
    for (i, j) in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    if E: s.add_clause([v(E[0][0], 0)]); s.add_clause([v(E[0][1], 1)])
    if N >= K:
        for c in range(K): s.add_clause([v(i, c) for i in range(N)])
    ok = s.solve(); col = None
    if ok:
        mm = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(K) if v(i, c) in mm) for i in range(N)])
    s.delete(); return col, len(E)

def beta5(X, lo=0.8):
    N = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); vals = np.unique(np.round(D[np.triu_indices(N, 1)], 12))
    vals = vals[vals >= lo]; a, b = 0, len(vals) - 1; best = None
    while a <= b:
        mid = (a + b) // 2; col, _ = far_colour(X, vals[mid])
        if col is None: best = vals[mid]; a = mid + 1
        else: b = mid - 1
    return best

def g_eval(P, X, col):
    D = np.sqrt(np.maximum((P * P).sum(1)[:, None] + (X * X).sum(1)[None, :] - 2 * P @ X.T, 0))
    feas = (D.max(1) <= 1 + 1e-12) & ((P * P).sum(1) <= r + 1e-12)
    G = np.full(len(P), np.inf)
    for k in range(K):
        idx = np.flatnonzero(col == k)
        if len(idx) == 0: return np.full(len(P), np.inf), feas, D
        G = np.minimum(G, D[:, idx].max(1))
    return G, feas, D

def kill_point(X, col, t, M=3000):
    N = len(X)
    A = rng.normal(size=(M, Dm)); A *= (R * rng.uniform(0, 1, M) ** (1.0 / Dm) / np.linalg.norm(A, axis=1))[:, None]
    W = rng.dirichlet(np.full(N, 0.3), size=M); B = W @ X + 0.05 * rng.normal(size=(M, Dm))
    C = X[rng.integers(0, N, M)] + 0.15 * rng.normal(size=(M, Dm))
    P = np.vstack([A, B, C])
    G, feas, D = g_eval(P, X, col)
    G = np.where(feas, G, -1); order = np.argsort(-G)[:12]
    best = (G[order[0]], P[order[0]])
    for o in order:
        p = P[o].copy()
        for it in range(3):
            d = np.sqrt(((p - X) ** 2).sum(1)); wit = [np.flatnonzero(col == k)[np.argmax(d[col == k])] for k in range(K)]
            cons = [{'type': 'ineq', 'fun': lambda z: np.r_[1 - ((z[:Dm] - X) ** 2).sum(1), r - z[:Dm] @ z[:Dm]]},
                    {'type': 'ineq', 'fun': lambda z, wit=wit: ((z[:Dm] - X[wit]) ** 2).sum(1) - z[Dm] ** 2}]
            res = minimize(lambda z: -z[Dm], np.r_[p, max(G[o], 0)], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            q = res.x[:Dm]; gq, fq, _ = g_eval(q[None], X, col)
            if fq[0] and gq[0] > best[0]: best = (gq[0], q.copy())
            if fq[0]: p = q
        if best[0] >= t: break
    return best

X = seed_pts(); NC = len(X); t0 = time.time(); hist = []
while len(X) < K:
    p = rng.normal(size=Dm); p *= R * rng.uniform(0.6, 1) / np.linalg.norm(p)
    if len(X) == 0 or np.sqrt(((X - p) ** 2).sum(1)).max() <= 1: X = np.vstack([X, p]) if len(X) else p[None]
log = open(out + '.jsonl', 'a')
while len(X) < MAXPTS:
    col, ne = far_colour(X, t)
    if col is None:
        rec = {'event': 'level', 't': round(t, 5), 'N': len(X), 'farE': ne, 'sec': round(time.time() - t0, 1)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec)); sys.stdout.flush()
        np.save(out + '_t%.4f.npy' % t, X); t += DT; continue
    gbest, p = kill_point(X, col, t)
    if gbest >= t or len(X) < NWARM:
        X = np.vstack([X, p])
    else:
        b = beta5(X)
        rec = {'event': 'stuck', 't': round(t, 5), 'N': len(X), 'farE': ne, 'best_g': round(float(gbest), 5), 'beta5': None if b is None else round(float(b), 5), 'sec': round(time.time() - t0, 1)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec)); sys.stdout.flush()
        if b is not None and b + DT / 4 < t: t = b + DT / 4
        else: X = np.vstack([X, p])
b = beta5(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
rec = {'event': 'final', 'r': r, 'seed': seedtype, 'N': len(X), 'beta5': None if b is None else round(float(b), 6), 'diam': round(float(D.max()), 9), 'rmax': round(float((X * X).sum(1).max()), 6), 'sec': round(time.time() - t0, 1)}
log.write(json.dumps(rec) + '\n'); print(json.dumps(rec)); np.save(out + '_final.npy', X)
