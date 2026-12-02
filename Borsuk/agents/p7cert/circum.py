"""Numerical: circumradius of the cell body K' (cell of p_1 within all unit balls) for given configurations.
Exposed points via support() over many a-space directions; smallest enclosing ball in the M-metric (= Euclidean in x)."""
import sys, math, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import cell_data_s, support
def body_points(s, ndir=3000, seed=0):
    E, M, eps, lam, r = cell_data_s(s)
    rng = np.random.default_rng(seed); pts = []
    # include the 16 vertex directions roughly + random
    for _ in range(ndir):
        c = rng.normal(size=4)
        a, nu, th, val = support(M, lam, r, c, tfinal=1e8)
        pts.append(a)
    return np.array(pts), M
def seb(pts, M):
    L = np.linalg.cholesky(M)          # |x|^2 = a'Ma = |L'a|^2
    X = pts @ L
    c = X.mean(0)
    f = lambda c: np.max(np.sum((X - c) ** 2, 1))
    for it in range(3):
        res = minimize(f, c, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000})
        c = res.x
    return math.sqrt(f(c)), np.linalg.solve(L.T, c)
for edge in [1.0, 0.95, 0.9, 0.868, 0.8, 0.75, 0.7, 0.688]:
    d = 1 - edge * edge; s = np.zeros(10); s[4] = d
    pts, M = body_points(s, 1500)
    D = 0
    X = pts @ np.linalg.cholesky(M)
    G = X @ X.T; nn = np.diag(G); D = math.sqrt(max(np.max(nn[:, None] + nn[None, :] - 2 * G), 0))
    R, a0 = seb(pts, M)
    E, M2, eps, lam, r = cell_data_s(s)
    print('edge %.3f r %.5f sampled diam %.4f circumradius %.4f (2R %.4f) centre a0 %s' % (edge, r, D, R, 2 * R, np.round(a0, 4)), flush=True)
