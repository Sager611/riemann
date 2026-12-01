#!/usr/bin/env python3
"""simplex8: like cellmax.py, but starts include perturbed few-level vectors; prints distinct local optimum values.
Usage: cellmax2.py n STARTS SEED mode(diam|star)"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, NS, seed, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
N = n + 1
rng = np.random.default_rng(seed)
def cons_point(off):
    sl = slice(off, off + N)
    return [{'type': 'eq', 'fun': lambda z, sl=sl: z[sl].sum() - 1.0},
            {'type': 'ineq', 'fun': lambda z, sl=sl: z[sl][0] - z[sl][1:]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: 1 + 2 * z[sl] - z[sl] @ z[sl]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: np.atleast_1d(1 - z[sl] @ z[sl])}]
def feasible(lam): return lam[0] >= lam.max() - 1e-12 and lam @ lam <= 1 + 2 * min(0, lam.min()) + 1e-12
def rand_point():
    for _ in range(10000):
        if rng.random() < 0.5:
            lam = rng.normal(size=N) * rng.uniform(0.05, 0.5)
        else:   # few-level: random set S containing 0 gets level s, rest level -r, plus noise
            k = rng.integers(1, N); S = np.r_[0, rng.choice(np.arange(1, N), k - 1, replace=False)]
            lam = np.full(N, -rng.uniform(0, 0.35)); lam[S] = rng.uniform(0, 0.6); lam += rng.normal(size=N) * 0.02
        lam += (1 - lam.sum()) / N
        i = np.argmax(lam); lam[[0, i]] = lam[[i, 0]]
        if feasible(lam): return lam
    raise RuntimeError
res = []
cons = cons_point(0) + cons_point(N)
if mode == 'diam':
    f = lambda z: -((z[:N] - z[N:]) ** 2).sum(); nv = 2 * N
else:
    cons += [{'type': 'ineq', 'fun': lambda z: z[:N] - z[2 * N]}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(-z[2 * N])},
             {'type': 'ineq', 'fun': lambda z: z[N:2 * N] - z[2 * N + 1]}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(-z[2 * N + 1])}]
    f = lambda z: z[:N] @ z[N:2 * N] - z[2 * N] - z[2 * N + 1]
for st in range(NS):
    l0, m0 = rand_point(), rand_point()
    z0 = np.r_[l0, m0] if mode == 'diam' else np.r_[l0, m0, min(0, l0.min()) - 0.01, min(0, m0.min()) - 0.01]
    r = minimize(f, z0, constraints=cons, method='SLSQP', options={'maxiter': 5000, 'ftol': 1e-15})
    z = r.x
    if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-8 for c in cons if c['type'] == 'ineq'):
        val = -r.fun if mode == 'diam' else r.fun
        res.append((val, z))
res.sort(key=lambda t: -t[0] if mode == 'diam' else t[0])
vals = np.array([v for v, _ in res])
u, cnt = np.unique(np.round(vals, 5), return_counts=True)
order = np.argsort(-u) if mode == 'diam' else np.argsort(u)
print(json.dumps({'n': n, 'mode': mode, 'feasible': len(res), 'distinct_values(top)': [[float(u[i]), int(cnt[i])] for i in order[:15]]}))
seen = []
for v, z in res:
    lam, mu = z[:N], z[N:2 * N]
    key = round(v, 5)
    if key in seen: continue
    seen.append(key)
    if len(seen) > 8: break
    print(json.dumps({'val': round(float(v), 8), 'lam': np.round(lam, 4).tolist(), 'mu': np.round(mu, 4).tolist()}))
