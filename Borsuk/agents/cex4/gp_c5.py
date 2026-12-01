#!/usr/bin/env python3
"""Lorentzian test: is C5 (odd wheel rim) a non-obtuse orthogonality graph of unit spacelike vectors in R^{p,q}?
Gram G: G_ii = 1, G_{i,i+1} = 0, G_{i,i+2} = g_i >= 0; need inertia with <= p positive, <= q negative eigenvalues.
Penalty = (p+1-th largest eigenvalue)_+^2 + ((q+1)-th smallest eigenvalue)_-^2; Nelder-Mead from random starts."""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(1)
def G(g):
    M = np.eye(5)
    for i in range(5):
        M[i, (i + 2) % 5] = M[(i + 2) % 5, i] = g[i]
    return M
def pen(z, p=2, q=1):
    g = z ** 2; ev = np.sort(np.linalg.eigvalsh(G(g)))[::-1]
    return max(ev[p], 0) ** 2 + min(ev[-(q + 1)], 0) ** 2
for p, q in ((2, 1), (3, 0), (2, 0), (3, 1)):
    best = (9, None)
    for s in range(200):
        r = minimize(pen, rng.uniform(0, 2, 5), args=(p, q), method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-16, 'maxiter': 20000})
        if r.fun < best[0]: best = (r.fun, r.x ** 2)
    print('signature <= (%d,%d): min penalty %.3e  g = %s  eig = %s' % (p, q, best[0], np.round(best[1], 4), np.round(np.sort(np.linalg.eigvalsh(G(best[1]))), 4)))
