#!/usr/bin/env python3
"""simplex8: cyclic tilted partition of Omega_n: x -> argmax_i (lam_i - kappa * lam_{i+1 mod N}).
kappa = 0 is Voronoi.  argmax is never a minimum coordinate (kappa < 1) -> list-compatible.
Max |lam - mu|^2 over cell_0(kappa) ∩ Omega (multistart SLSQP; starts include perturbed two-level points).
Usage: tilt.py n kappa starts seed"""
import sys, json, itertools, math, numpy as np
from scipy.optimize import minimize
n, kap, NS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
N = n + 1; rng = np.random.default_rng(seed)
def sig(l): return l - kap * np.roll(l, -1)
def cellcons(off):
    sl = slice(off, off + N)
    return [{'type': 'eq', 'fun': lambda z, sl=sl: z[sl].sum() - 1.0},
            {'type': 'ineq', 'fun': lambda z, sl=sl: sig(z[sl])[0] - sig(z[sl])[1:]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: 1 + 2 * z[sl] - z[sl] @ z[sl]},
            {'type': 'ineq', 'fun': lambda z, sl=sl: np.atleast_1d(1 - z[sl] @ z[sl])}]
cons = cellcons(0) + cellcons(N)
SR = {}
for kk in range(1, N):
    a = (N - kk) ** 2 / kk + (N - kk); b = 2 * (N - kk) / kk + 2; c = 1 / kk - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[kk] = ((1 + (N - kk) * r) / kk, r)
def tl(S, kk): s, r = SR[kk]; l = np.full(N, -r); l[list(S)] = s; return l
twol = [tl(S, kk) for kk in range(2, N) for S in itertools.combinations(range(N), kk)]
def incell(l): s = sig(l); return s[0] >= s.max() - 1e-9 and l @ l <= 1 + 2 * min(0, l.min()) + 1e-9
twol0 = [t for t in twol if incell(t)]
def rp():
    if rng.random() < 0.6 and twol0:
        l = twol0[rng.integers(len(twol0))] + rng.normal(size=N) * 0.02
    else:
        l = rng.normal(size=N) * rng.uniform(0.05, 0.4)
    l += (1 - l.sum()) / N
    return l
best = (-1, None); vals = []
for st in range(NS):
    z0 = np.r_[rp(), rp()]
    r = minimize(lambda z: -((z[:N] - z[N:]) @ (z[:N] - z[N:])), z0, constraints=cons, method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-15})
    z = r.x
    if all(np.min(np.atleast_1d(c['fun'](z))) >= -1e-8 for c in cons if c['type'] == 'ineq') and abs(z[:N].sum() - 1) < 1e-8 and abs(z[N:].sum() - 1) < 1e-8:
        vals.append(-r.fun)
        if -r.fun > best[0]: best = (-r.fun, z)
z = best[1]
print(json.dumps({'n': n, 'kappa': kap, 'feasible': len(vals), 'max|lam-mu|^2': round(best[0], 6), 'diam': round(math.sqrt(best[0] / 2), 5),
                  'lam': np.round(z[:N], 4).tolist(), 'mu': np.round(z[N:], 4).tolist()}))
