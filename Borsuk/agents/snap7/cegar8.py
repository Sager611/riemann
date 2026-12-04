#!/usr/bin/env python3
"""snap7 CEGAR-t in R^D with K colours (default D = 7, K = 8): adversarial growth of a diameter-<=1 set X inside the fixed
circumball B(0, sqrt r), maximising beta_K(X) = largest t such that the far graph F_t(X) = {pairs at distance >= t} is not
K-colourable. Generalises agents/cex4/cegar_t.py (D = 4, K = 5).
Loop at target t: SAT K-colouring c of F_t(X); kill point p in B(0, sqrt r) cap (cap_x B(x, 1)) maximising
g(p) = min_k max_{x in class k} |p - x|; add p if g(p) >= t; when F_t(X) is UNSAT raise t by DT.
Seeds (contacts first, canonical position in the first coordinates, fixed): simpM = regular (M-1)-simplex of M contacts,
side sqrt(2 r M/(M-1)) (= 1 at r = (M-1)/(2M), the top of row M); 'tri' = simp3, 'tet' = simp4.
Numerical only. Usage: cegar8.py r SEED t0 DT MAXPTS RNGSEED OUT [NWARM] [D] [K] [WARM.npy]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
r, seedtype, t, DT, MAXPTS, seed, out = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
NWARM = int(sys.argv[8]) if len(sys.argv) > 8 else 60
D = int(sys.argv[9]) if len(sys.argv) > 9 else 7
K = int(sys.argv[10]) if len(sys.argv) > 10 else 8
WARM = sys.argv[11] if len(sys.argv) > 11 else None        # optional warm start: npy file (contacts first, same seed type)
rng = np.random.default_rng(seed); R = np.sqrt(r)

def simplex_dirs(m):
    E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); B = U[:, :m - 1] * s[:m - 1]
    B /= np.linalg.norm(B, axis=1)[:, None]; return B
def seed_pts():
    name = {'tri': 'simp3', 'tet': 'simp4'}.get(seedtype, seedtype)
    if name == 'none': return np.zeros((0, D))
    M = int(name[4:]); P = simplex_dirs(M)
    return R * np.c_[P, np.zeros((M, D - (M - 1)))]

def far_colour(X, t, budget=None):
    N = len(X); G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(N, 1); m = D2[iu] >= t * t - 1e-12; E = list(zip(iu[0][m].tolist(), iu[1][m].tolist()))
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N):
        s.add_clause([v(i, c) for c in range(K)])
        for c1 in range(K):
            for c2 in range(c1 + 1, K): s.add_clause([-v(i, c1), -v(i, c2)])
    for (i, j) in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    for i in range(min(NC, K)): s.add_clause([v(i, i)])          # contacts pairwise at distance >= t: distinct colours
    if N >= K:
        for c in range(K): s.add_clause([v(i, c) for i in range(N)])   # all colours used (equisatisfiable for N >= K)
    if budget is None: ok = s.solve()
    else:
        s.conf_budget(budget); ok = s.solve_limited()
    col = None
    if ok:
        mm = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(K) if v(i, c) in mm) for i in range(N)])
    s.delete(); return ok, col, len(E)

def betaK(X, lo):
    N = len(X); G = X @ X.T; nn = np.diag(G); D2 = np.maximum(nn[:, None] + nn[None] - 2 * G, 0)
    vals = np.unique(np.round(np.sqrt(D2[np.triu_indices(N, 1)]), 12)); vals = vals[vals >= lo]
    a, b = 0, len(vals) - 1; best = None
    while a <= b:
        mid = (a + b) // 2; ok, col, _ = far_colour(X, vals[mid], budget=300000)
        if ok is False: best = vals[mid]; a = mid + 1
        else: b = mid - 1
    return best

def g_eval(P, X, col):
    D2 = (P * P).sum(1)[:, None] + (X * X).sum(1)[None] - 2 * P @ X.T; Dm = np.sqrt(np.maximum(D2, 0))
    feas = (Dm.max(1) <= 1 + 1e-12) & ((P * P).sum(1) <= r + 1e-12)
    G = np.full(len(P), np.inf)
    for k in range(K):
        idx = np.flatnonzero(col == k)
        if len(idx) == 0: return np.full(len(P), np.inf), feas
        G = np.minimum(G, Dm[:, idx].max(1))
    return G, feas

def kill_point(X, col, t, M=6000):
    N = len(X)
    A = rng.normal(size=(M, D)); A *= (R * rng.uniform(0, 1, M) ** (1 / D) / np.linalg.norm(A, axis=1))[:, None]
    S = rng.normal(size=(M, D)); S *= (R / np.linalg.norm(S, axis=1))[:, None]
    W = rng.dirichlet(np.full(N, 0.3), size=M); B = W @ X + 0.05 * rng.normal(size=(M, D))
    C = X[rng.integers(0, N, M)] + 0.15 * rng.normal(size=(M, D))
    P = np.vstack([A, S, B, C])
    G, feas = g_eval(P, X, col)
    G = np.where(feas, G, -1); order = np.argsort(-G)[:12]
    best = (G[order[0]], P[order[0]])
    for o in order:
        p = P[o].copy()
        for it in range(3):
            d = np.sqrt(((p - X) ** 2).sum(1)); wit = [np.flatnonzero(col == k)[np.argmax(d[col == k])] for k in range(K)]
            cons = [{'type': 'ineq', 'fun': lambda z: np.r_[1 - ((z[:D] - X) ** 2).sum(1), r - z[:D] @ z[:D]]},
                    {'type': 'ineq', 'fun': lambda z, wit=wit: ((z[:D] - X[wit]) ** 2).sum(1) - z[D] ** 2}]
            res = minimize(lambda z: -z[D], np.r_[p, max(G[o], 0)], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            q = res.x[:D]; gq, fq = g_eval(q[None], X, col)
            if fq[0] and gq[0] > best[0]: best = (gq[0], q.copy())
            if fq[0]: p = q
        if best[0] >= t: break
    return best

X = seed_pts(); NC = len(X); t0 = time.time()
if WARM:
    XW = np.load(WARM); assert np.allclose(XW[:NC], X, atol=1e-9) or NC == 0, 'warm set contacts differ'
    X = XW.copy()
while len(X) < K:
    p = rng.normal(size=D); p *= R * rng.uniform(0.6, 1) / np.linalg.norm(p)
    if len(X) == 0 or np.sqrt(((X - p) ** 2).sum(1)).max() <= 1: X = np.vstack([X, p]) if len(X) else p[None]
log = open(out + '.jsonl', 'a')
log.write(json.dumps({'event': 'start', 'r': r, 'seed': seedtype, 't0': t, 'DT': DT, 'D': D, 'K': K, 'rng': seed}) + '\n'); log.flush()
while len(X) < MAXPTS:
    ok, col, ne = far_colour(X, t)
    if not ok:
        rec = {'event': 'level', 't': round(t, 5), 'N': len(X), 'farE': ne, 'sec': round(time.time() - t0, 1)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec)); sys.stdout.flush()
        np.save(out + '_t%.4f.npy' % t, X); t += DT; continue
    gbest, p = kill_point(X, col, t)
    if gbest >= t or len(X) < NWARM:
        X = np.vstack([X, p])
    else:
        b = betaK(X, t - 0.1)
        rec = {'event': 'stuck', 't': round(t, 5), 'N': len(X), 'farE': ne, 'best_g': round(float(gbest), 5), 'beta': None if b is None else round(float(b), 5), 'sec': round(time.time() - t0, 1)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec)); sys.stdout.flush()
        if b is None: t -= DT                      # target too high for the current set (or SAT budget hit): lower it
        elif b + DT / 4 < t: t = b + DT / 4
        else: X = np.vstack([X, p])
    if len(X) % 25 == 0: np.save(out + '_cur.npy', X)
b = betaK(X, 0.75)
Dm = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0))
rec = {'event': 'final', 'r': r, 'seed': seedtype, 'N': len(X), 'beta': None if b is None else round(float(b), 6), 'diam': round(float(Dm.max()), 9), 'rmax': round(float((X * X).sum(1).max()), 6), 'sec': round(time.time() - t0, 1)}
log.write(json.dumps(rec) + '\n'); print(json.dumps(rec)); np.save(out + '_final.npy', X)
