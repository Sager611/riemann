#!/usr/bin/env python3
"""cex4 R5: CEGAR with continuous kill points inside a fixed outer body Omega = B(0, sqrt r) cap_i B(p_i, 1).
Finds a small set S in Omega whose far graph at threshold t (pairs at distance >= t) is not 5-colourable (=> beta_5(Omega) >= t),
or stalls (best kill value < t).  Kill point for a 5-colouring c of S: x in Omega maximising g(x) = min_k max_{y in class k} |x - y|.
Usage: r5_cegar.py EDGES t MAXPTS SEED OUTPREFIX [NCAND] [NSEED]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
sys.path.insert(0, 'Borsuk/agents/cex4')
from r5lib import embed, weights, sample
e = [float(x) for x in sys.argv[1].split(',')]; t = float(sys.argv[2]); MAXPTS, seed, outp = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NC = int(sys.argv[6]) if len(sys.argv) > 6 else 20000
NSEED = int(sys.argv[7]) if len(sys.argv) > 7 else 300
rng = np.random.default_rng(seed); P, r = embed(e); R = np.sqrt(r)
def inside(X): return ((X * X).sum(1) <= r + 1e-12) & (((X[:, None, :] - P[None]) ** 2).sum(-1) <= 1 + 1e-12).all(1)
CAND = sample(P, r, NC, 0, rng)          # boundary candidates
def colour(S, t):
    N = len(S); nn = (S * S).sum(1); D2 = nn[:, None] + nn[None] - 2 * S @ S.T; iu = np.triu_indices(N, 1); m = D2[iu] >= t * t
    U, V = iu[0][m], iu[1][m]; s = Cadical153(); v = lambda i, c: i * 5 + c + 1
    for i in range(N):
        s.add_clause([v(i, c) for c in range(5)])
        for c1 in range(5):
            for c2 in range(c1 + 1, 5): s.add_clause([-v(i, c1), -v(i, c2)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    if len(U): s.add_clause([v(int(U[0]), 0)]); s.add_clause([v(int(V[0]), 1)])
    for c in range(5): s.add_clause([v(i, c) for i in range(N)])
    ok = s.solve(); col = None
    if ok:
        mm = set(l for l in s.get_model() if l > 0); col = np.array([next(c for c in range(5) if v(i, c) in mm) for i in range(N)])
    s.delete(); return col, int(m.sum())
def gval(X, S, col):
    D = np.sqrt(np.maximum((X * X).sum(1)[:, None] + (S * S).sum(1)[None] - 2 * X @ S.T, 0)); G = np.full(len(X), np.inf)
    for k in range(5):
        idx = np.flatnonzero(col == k)
        if len(idx) == 0: return np.full(len(X), -1.0)
        G = np.minimum(G, D[:, idx].max(1))
    return G
def kill(S, col):
    G = gval(CAND, S, col); order = np.argsort(-G)[:15]; best = (G[order[0]], CAND[order[0]])
    for o in order:
        x = CAND[o].copy()
        for it in range(2):
            d = np.sqrt(((x - S) ** 2).sum(1)); wit = [np.flatnonzero(col == k)[np.argmax(d[col == k])] for k in range(5)]
            cons = [{'type': 'ineq', 'fun': lambda z: np.r_[1 - ((z[:4] - P) ** 2).sum(1), r - z[:4] @ z[:4]]},
                    {'type': 'ineq', 'fun': lambda z, wit=wit: ((z[:4] - S[wit]) ** 2).sum(1) - z[4] ** 2}]
            res = minimize(lambda z: -z[4], np.r_[x, G[o]], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-13})
            y = res.x[:4]
            if inside(y[None])[0]:
                gy = gval(y[None], S, col)[0]
                if gy > best[0]: best = (gy, y.copy())
                x = y
    return best
S = np.vstack([P, [[0, 0, 0, 0]]]) if False else P.copy()
# add the two 'poles' along the normal of the heavy hyperplane
A = np.vstack([P[1] - P[0], P[2] - P[0], (P[3] + P[4]) / 2 - P[0]]); nrm = np.linalg.svd(A)[2][-1]
for sgn in (1, -1):
    d = sgn * nrm; s_ = min(R, min(d @ p + np.sqrt((d @ p) ** 2 + 1 - r) for p in P)); S = np.vstack([S, d * s_ * (1 - 1e-12)])
S = np.vstack([S, CAND[rng.choice(len(CAND), NSEED, replace=False)]])
t0 = time.time(); log = open(outp + '.jsonl', 'a'); res = 'MAXPTS'
while len(S) < MAXPTS:
    col, ne = colour(S, t)
    if col is None: res = 'UNSAT'; break
    g, x = kill(S, col)
    if g < t:
        res = 'STALL'; rec = {'event': 'stall', 'N': len(S), 'best_g': round(float(g), 5)}; log.write(json.dumps(rec) + '\n'); break
    S = np.vstack([S, x])
    if len(S) % 50 == 0:
        print(json.dumps({'N': len(S), 'farE': ne, 'g': round(float(g), 4), 'sec': round(time.time() - t0, 1)}), flush=True)
out = {'r': r, 't': t, 'result': res, 'N': len(S), 'sec': round(time.time() - t0, 1)}
print(json.dumps(out)); log.write(json.dumps(out) + '\n'); np.save(outp + '_S.npy', S)
