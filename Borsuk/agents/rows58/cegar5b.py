#!/usr/bin/env python3
"""rows58 far CEGAR (X-dependent margin ceiling) in R^D, K colours, at the three-contact endpoint r = 1/3.
Grow an ADMISSIBLE set X (all pairwise distances <= 1, inside B(0, sqrt r); first 3 rows = unit equilateral contact triangle
in the x1x2-plane) maximising beta_K(X) = largest t such that the far graph {pairs at distance >= t} is not K-colourable.
Kill point for a K-colouring c of the far graph at target t: admissible p with g(p) = min_k max_{x in class k} |p - x| >= t.
Candidates: circumsphere points, points on unit spheres around points of X (pulled into the ball), interior points;
top candidates refined by SLSQP (maximise z: |p - x_k| >= z for the farthest witness x_k of each class, |p - x| <= 1, |p|^2 <= r).
Numerical only.  Usage: cegar5b.py t0 DT MAXPTS SEED OUT [D] [K] [SEEDSET: tri|tri+ico|tri+reu] [M]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153

t, DT, MAXPTS, seed, out = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
D = int(sys.argv[6]) if len(sys.argv) > 6 else 5
K = int(sys.argv[7]) if len(sys.argv) > 7 else D + 1
SEEDSET = sys.argv[8] if len(sys.argv) > 8 else 'tri'
M = int(sys.argv[9]) if len(sys.argv) > 9 else 4000
NWARM = int(sys.argv[10]) if len(sys.argv) > 10 else 60
import os
from fractions import Fraction
rng = np.random.default_rng(seed); r = float(Fraction(os.environ.get('R_SQ', '1/3'))); R = np.sqrt(r)
P = np.zeros((3, D))
for i, a in enumerate((90.0, 210.0, 330.0)):
    P[i, 0], P[i, 1] = R * np.cos(np.radians(a)), R * np.sin(np.radians(a))
X = P.copy()
if 'ico' in SEEDSET and D >= 5:
    g = (1 + 5 ** 0.5) / 2
    ico = np.array([[0, s1, s2 * g] for s1 in (1, -1) for s2 in (1, -1)] + [[s1, s2 * g, 0] for s1 in (1, -1) for s2 in (1, -1)] + [[s2 * g, 0, s1] for s1 in (1, -1) for s2 in (1, -1)], float)
    ico /= np.linalg.norm(ico, axis=1, keepdims=True)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    B = np.zeros((12, D)); B[:, 2:5] = 0.5 * ico @ Q.T
    X = np.vstack([X, B])
if 'star' in SEEDSET and D == 5:
    # contact star of p_0: Sigma_0 = {-p_0/2 + u/2 : u unit, u perp p_0}; u-basis (e_hat = p_1 - p_2 (unit, in W), e3, e4, e5);
    # sample = 600-cell vertices (contains +-e_hat, i.e. p_1, p_2)
    import itertools
    gr = (1 + 5 ** 0.5) / 2; V6 = []
    for sg in itertools.product([-1, 1], repeat=4): V6.append(np.array(sg) * 0.5)
    for i in range(4):
        for sg in (-1, 1):
            e = np.zeros(4); e[i] = sg; V6.append(e)
    base = np.array([gr, 1, 1 / gr]) / 2
    evp = [p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evp:
        for sg in itertools.product([-1, 1], repeat=3):
            v = np.zeros(4); vals = base * np.array(sg); v[p[0]], v[p[1]], v[p[2]], v[p[3]] = vals[0], vals[1], vals[2], 0
            V6.append(v)
    V6 = np.unique(np.round(np.array(V6), 12), axis=0)
    eh = (P[1] - P[2]); eh /= np.linalg.norm(eh)
    Bm = np.zeros((4, D)); Bm[0] = eh; Bm[1, 2] = Bm[2, 3] = Bm[3, 4] = 1
    U = V6 @ Bm
    S0 = -P[0] / 2 + U / 2
    keep = np.linalg.norm(S0 - P[1], axis=1) > 1e-9
    keep &= np.linalg.norm(S0 - P[2], axis=1) > 1e-9
    X = np.vstack([X, S0[keep]])
if 'reu' in SEEDSET:
    X = np.vstack([X, -(1 - R) * P / R])

def dist2(A, B):
    return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None, :] - 2 * A @ B.T, 0)

def far_colour(X, t):
    N = len(X); Dm = np.sqrt(dist2(X, X)); iu = np.triu_indices(N, 1); m = Dm[iu] >= t - 1e-12
    E = list(zip(iu[0][m].tolist(), iu[1][m].tolist()))
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N):
        s.add_clause([v(i, c) for c in range(K)])
    for (i, j) in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    if np.sqrt(3 * r) >= t - 1e-12:
        for i in range(3): s.add_clause([v(i, i)])        # contacts pairwise far (side sqrt(3r) >= t)
    deg = np.zeros(N, int)
    for (i, j) in E: deg[i] += 1; deg[j] += 1
    NI = np.flatnonzero(deg > 0)
    if len(NI) >= K:                                      # every colour used on non-isolated vertices
        for c in range(K): s.add_clause([v(int(i), c) for i in NI])
    ok = s.solve(); col = None
    if ok:
        mm = set(l for l in s.get_model() if l > 0)
        col = np.array([next(c for c in range(K) if v(i, c) in mm) for i in range(N)])
        col[deg == 0] = -1                                # isolated vertices: in no class (any colour fits)
    s.delete(); return col, len(E)

def beta(X, lo=0.7):
    N = len(X); Dm = np.sqrt(dist2(X, X)); vals = np.unique(np.round(Dm[np.triu_indices(N, 1)], 12)); vals = vals[vals >= lo]
    a, b = 0, len(vals) - 1; best = None
    while a <= b:
        mid = (a + b) // 2; col, _ = far_colour(X, vals[mid])
        if col is None: best = vals[mid]; a = mid + 1
        else: b = mid - 1
    return best

def gvals(C, X, col):
    Dm = np.sqrt(dist2(C, X))
    feas = (Dm.max(1) <= 1 + 1e-12) & ((C * C).sum(1) <= r + 1e-12)
    G = np.full(len(C), np.inf)
    for k in range(K):
        idx = np.flatnonzero(col == k)
        if len(idx) == 0: continue
        G = np.minimum(G, Dm[:, idx].max(1))
    return np.where(feas, G, -1.0)

def candidates(X):
    N = len(X)
    u = rng.normal(size=(M, D)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    A = R * u                                                           # circumsphere
    v = rng.normal(size=(M, D)); v /= np.linalg.norm(v, axis=1, keepdims=True)
    Bc = X[rng.integers(0, N, M)] + v                                    # unit spheres around X
    nb = np.linalg.norm(Bc, axis=1); Bc *= np.minimum(1, R / np.maximum(nb, 1e-12))[:, None]
    w = rng.normal(size=(M, D)); w /= np.linalg.norm(w, axis=1, keepdims=True)
    Cc = w * (R * rng.uniform(0.5, 1, M) ** (1.0 / D))[:, None]
    Dd = X[rng.integers(0, N, M)] + 0.08 * rng.normal(size=(M, D))
    nd = np.linalg.norm(Dd, axis=1); Dd *= np.minimum(1, R / np.maximum(nd, 1e-12))[:, None]
    return np.vstack([A, Bc, Cc, Dd])

def refine(p, X, col, z0):
    d = np.sqrt(((p - X) ** 2).sum(1))
    wit = [np.flatnonzero(col == k)[np.argmax(d[col == k])] for k in range(K) if (col == k).any()]
    if not wit: return p
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[1 - ((z[:D] - X) ** 2).sum(1), r - z[:D] @ z[:D]],
             'jac': lambda z: np.c_[np.vstack([-2 * (z[:D] - X), -2 * z[:D][None]]), np.zeros(len(X) + 1)]},
            {'type': 'ineq', 'fun': lambda z, wit=wit: ((z[:D] - X[wit]) ** 2).sum(1) - z[D] ** 2,
             'jac': lambda z, wit=wit: np.c_[2 * (z[:D] - X[wit]), -2 * z[D] * np.ones(len(wit))]}]
    res = minimize(lambda z: -z[D], np.r_[p, z0], jac=lambda z: np.r_[np.zeros(D), -1.0], constraints=cons, method='SLSQP',
                   options={'maxiter': 400, 'ftol': 1e-13})
    return res.x[:D]

def structured(n):
    # S'-type Pi-spheres: w = alpha * p_i-hat (+ small transverse), |b| = rho, random b-directions
    i = rng.integers(0, 3, n); al = rng.uniform(0.0, 0.33, n); be = rng.uniform(-0.08, 0.08, n)
    ph = P[i, :2] / R; e = np.c_[-ph[:, 1], ph[:, 0]]
    w = al[:, None] * ph + be[:, None] * e
    rho = np.sqrt(np.maximum(r - (w * w).sum(1), 0)) * rng.uniform(0.75, 1.0, n)
    u = rng.normal(size=(n, D - 2)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    return np.c_[w, rho[:, None] * u]

def greedy_ext(X, col, t, C):
    """extend the colouring over admissible candidates C (most constrained first); return the first candidate that fits no class"""
    Dm = np.sqrt(dist2(C, X))
    adm = (Dm.max(1) <= 1 + 1e-12) & ((C * C).sum(1) <= r + 1e-12)
    C = C[adm]; Dm = Dm[adm]
    if len(C) == 0: return None
    Mx = np.stack([np.where(col == k, 1, 0) for k in range(K)])          # class membership of X
    conf = np.zeros((len(C), K), bool)
    for k in range(K):
        idx = np.flatnonzero(col == k)
        if len(idx): conf[:, k] = (Dm[:, idx] >= t).any(1)
    order = np.argsort(-conf.sum(1))
    assigned = {k: [] for k in range(K)}
    for o in order.tolist():
        ok = [k for k in range(K) if not conf[o, k]]
        # phantom conflicts with already assigned candidates (only pairs at distance in [t, 1])
        ok2 = []
        for k in ok:
            A = assigned[k]
            if A:
                dd = np.sqrt(((C[A] - C[o]) ** 2).sum(1))
                if ((dd >= t) & (dd <= 1)).any(): continue
            ok2.append(k)
        if not ok2: return C[o].copy()
        assigned[ok2[0]].append(o)
    return None

def kill(X, col, t):
    C = np.vstack([candidates(X), structured(M)]); G = gvals(C, X, col)
    order = np.argsort(-G)[:24]
    best = (G[order[0]], C[order[0]])
    for o in order:
        if G[o] < 0: break
        p = C[o].copy()
        for it in range(3):
            q = refine(p, X, col, max(G[o], 0))
            gq = gvals(q[None], X, col)[0]
            if gq > best[0]: best = (gq, q.copy())
            if gq < 0: break
            p = q
        if best[0] >= t: break
    return best

t0 = time.time(); log = open(out + '.jsonl', 'a'); stuck = 0; best_level = None
while len(X) < MAXPTS:
    col, ne = far_colour(X, t)
    if col is None:
        rec = {'event': 'level', 't': round(t, 5), 'N': len(X), 'farE': ne, 'sec': round(time.time() - t0, 1)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec), flush=True)
        np.save(out + '_t%.4f.npy' % t, X); best_level = t; t += DT; stuck = 0; continue
    g, p = kill(X, col, t)
    if g < t:
        q = greedy_ext(X, col, t, np.vstack([candidates(X), structured(M)]))
        if q is not None: g, p = t, q
    if g >= t or (len(X) < NWARM and g > 0):
        X = np.vstack([X, p]); stuck = 0
    else:
        stuck += 1
        if stuck >= 4:
            b = beta(X)
            rec = {'event': 'stuck', 't': round(t, 5), 'N': len(X), 'best_g': round(float(g), 5), 'beta': None if b is None else round(float(b), 5), 'sec': round(time.time() - t0, 1)}
            log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec), flush=True)
            if g > 0: X = np.vstack([X, p])
            stuck = 0
            if b is not None and b + DT / 4 < t: t = b + DT / 4
    if len(X) % 25 == 0:
        print(json.dumps({'N': len(X), 't': round(t, 4), 'g': round(float(g), 4), 'sec': round(time.time() - t0, 1)}), flush=True)
Dm = np.sqrt(dist2(X, X))
b = beta(X)
rec = {'event': 'final', 'N': len(X), 'beta': None if b is None else round(float(b), 6), 'best_level': best_level, 'diam': round(float(Dm.max()), 12),
       'rmax2': round(float((X * X).sum(1).max()), 12), 'sec': round(time.time() - t0, 1), 'seedset': SEEDSET, 'D': D, 'K': K}
log.write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); np.save(out + '_final.npy', X)
