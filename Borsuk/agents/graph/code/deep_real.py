#!/usr/bin/env python3
"""Deep realisability test of one graph H in R^d: random starts + structured starts (realise H - v, insert v by least squares on
its neighbours, then re-optimise H).  Prints the best penalty per strategy; saves the best configuration.
Usage: deep_real.py critsub.jsonl TRIAL d RANDOM_STARTS STRUCT_ROUNDS SEED OUT.npy"""
import sys, json, numpy as np
from scipy.optimize import minimize
fn, T, d, NR, NSR, seed, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(seed)
rec = [json.loads(l) for l in open(fn)][T]
N = len(rec['verts']); E = [tuple(e) for e in rec['edges']]
def make(vs):
    idx = {v: i for i, v in enumerate(vs)}; n = len(vs)
    Es = {(min(idx[a], idx[b]), max(idx[a], idx[b])) for a, b in E if a in idx and b in idx}
    P = np.array([(i, j) for i in range(n) for j in range(i + 1, n)]); isE = np.array([(i, j) in Es for i, j in P])
    def f(z):
        X = z.reshape(n, d); D = X[P[:, 0]] - X[P[:, 1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum()
        G = (4 * r)[:, None] * D; g = np.zeros_like(X); np.add.at(g, P[:, 0], G); np.add.at(g, P[:, 1], -G)
        return val, g.ravel()
    return f, n
def opt(f, z0):
    r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 50000, 'gtol': 1e-15, 'ftol': 1e-17})
    return r.fun, r.x
fH, n = make(list(range(N)))
best = (np.inf, None)
for s in range(NR):
    val, x = opt(fH, rng.normal(size=N * d) * rng.uniform(0.2, 0.5))
    if val < best[0]: best = (val, x)
print(json.dumps({'strategy': 'random', 'starts': NR, 'best': best[0]}), flush=True)
nbr = [set() for _ in range(N)]
for a, b in E: nbr[a].add(b); nbr[b].add(a)
bs = (np.inf, None)
for rd in range(NSR):
    v = int(rng.integers(N)); vs = [u for u in range(N) if u != v]
    fV, m = make(vs)
    sub = (np.inf, None)
    for s in range(6):
        val, x = opt(fV, rng.normal(size=m * d) * rng.uniform(0.2, 0.5))
        if val < sub[0]: sub = (val, x)
        if val < 1e-12: break
    X = np.zeros((N, d)); X[vs] = sub[1].reshape(m, d)
    # place v: minimise sum over neighbours (|x - p_u|^2 - 1)^2 + nonneighbours max(0, |x-p_u|^2-1)^2
    def g(y):
        D = X[vs] - y; s_ = (D * D).sum(1) - 1; isn = np.array([u in nbr[v] for u in vs])
        r_ = np.where(isn, s_, np.maximum(s_, 0)); return (r_ * r_).sum(), (-4 * r_)[:, None].T @ D
    yb = (np.inf, None)
    for s in range(20):
        rr = minimize(lambda y: (g(y)[0], g(y)[1].ravel()), X[vs].mean(0) + rng.normal(size=d) * 0.5, jac=True, method='L-BFGS-B')
        if rr.fun < yb[0]: yb = (rr.fun, rr.x)
    X[v] = yb[1]
    val, x = opt(fH, X.ravel())
    if val < bs[0]: bs = (val, x)
    print(json.dumps({'round': rd, 'v': v, 'sub_pen': sub[0], 'insert_pen': yb[0], 'after': val}), flush=True)
print(json.dumps({'strategy': 'structured', 'rounds': NSR, 'best': bs[0]}), flush=True)
bb = best if best[0] < bs[0] else bs
np.save(OUT, bb[1].reshape(N, d))
