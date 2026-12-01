#!/usr/bin/env python3
"""Numerical exploration (simplex8): closed Voronoi cell C_0 of the regular unit n-simplex inside
Omega = B(c,R) cap_j B(v_j,1), barycentric coordinates lam (sum 1), |x-y|^2 = |lam-mu|^2/2.
Omega: |lam|^2 <= 1 + 2 min(0, min_j lam_j).  Cell C_0: lam_0 >= lam_j.
mode 'diam': maximise |lam-mu|^2 over C_0 x C_0 (multistart SLSQP); prints top local maxima.
mode 'star': minimise <lam,mu> - min(0,min lam) - min(0,min mu) (inequality (*)).
Usage: cellmax.py n STARTS SEED mode"""
import sys, json, numpy as np
from scipy.optimize import minimize
n, NS, seed, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
N = n + 1
rng = np.random.default_rng(seed)
def cons_point(off):
    sl = slice(off, off + N)
    c = [{'type': 'eq', 'fun': lambda z, sl=sl: z[sl].sum() - 1.0},
         {'type': 'ineq', 'fun': lambda z, sl=sl: z[sl][0] - z[sl][1:]},
         {'type': 'ineq', 'fun': lambda z, sl=sl: 1 + 2 * z[sl] - z[sl] @ z[sl]},
         {'type': 'ineq', 'fun': lambda z, sl=sl: np.atleast_1d(1 - z[sl] @ z[sl])}]
    return c
def rand_point():
    while True:
        lam = rng.normal(size=N) * rng.uniform(0.05, 0.5)
        lam += (1 - lam.sum()) / N
        i = np.argmax(lam); lam[[0, i]] = lam[[i, 0]]
        if lam @ lam <= 1 + 2 * min(0, lam.min()): return lam
res_list = []
if mode == 'diam':
    cons = cons_point(0) + cons_point(N)
    f = lambda z: -((z[:N] - z[N:]) ** 2).sum()
    for st in range(NS):
        z0 = np.r_[rand_point(), rand_point()]
        r = minimize(f, z0, constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        ok = all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq') and abs(z[:N].sum() - 1) < 1e-9 and abs(z[N:].sum() - 1) < 1e-9
        if ok: res_list.append((-r.fun, z))
else:
    # variables lam (N), mu (N), s, t ; minimise <lam,mu> - s - t, s <= lam_j, s <= 0, t <= mu_j, t <= 0
    cons = cons_point(0) + cons_point(N)
    cons += [{'type': 'ineq', 'fun': lambda z: z[:N] - z[2 * N]}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(-z[2 * N])},
             {'type': 'ineq', 'fun': lambda z: z[N:2 * N] - z[2 * N + 1]}, {'type': 'ineq', 'fun': lambda z: np.atleast_1d(-z[2 * N + 1])}]
    f = lambda z: z[:N] @ z[N:2 * N] - z[2 * N] - z[2 * N + 1]
    for st in range(NS):
        l0, m0 = rand_point(), rand_point()
        z0 = np.r_[l0, m0, min(0, l0.min()) - 0.01, min(0, m0.min()) - 0.01]
        r = minimize(f, z0, constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
        z = r.x
        ok = all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-9 for c in cons if c['type'] == 'ineq')
        if ok: res_list.append((-r.fun, z))   # store -value so that sorting descending = most violating
res_list.sort(key=lambda t: -t[0])
vals = np.array([v for v, _ in res_list])
print(json.dumps({'n': n, 'mode': mode, 'feasible': len(res_list), 'best': float(vals[0]) if len(vals) else None,
                  'hist_top': np.round(vals[:20], 6).tolist()}))
seen = []
for v, z in res_list[:200]:
    lam, mu = z[:N], z[N:2 * N]
    key = (tuple(np.round(np.sort(lam), 4)), tuple(np.round(np.sort(mu), 4)))
    if key in seen: continue
    seen.append(key)
    if len(seen) > 12: break
    print(json.dumps({'val': round(float(v), 8), 'lam': np.round(lam, 4).tolist(), 'mu': np.round(mu, 4).tolist()}))
