"""cafan_cells.py - cell diameters of the contact-aligned regular fan F(0, 0) over Omega_3 and the worst pairs (open3b)."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
sys.argv = ['x', 'eval']
exec(open('Borsuk/agents/open3b/cafan.py').read().split("if sys.argv[1] == 'eval':")[0])
rng = np.random.default_rng(5)
def sample(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X = d * (c3b.R * rng.uniform(0, 1, n) ** 0.25)[:, None]; X = np.vstack([X, d[: n // 2] * c3b.R])
    return X[np.all(c3b.dist2(X, c3b.P) <= 1, 1)]
S = sample(200000); V = dirs(0.0); cl = np.argmax(S @ V.T, 1)
for k in range(5):
    Y = S[cl == k]
    if len(Y) > 3000: Y = Y[rng.choice(len(Y), 3000, replace=False)]
    D2 = c3b.dist2(Y); i, j = np.unravel_index(np.argmax(D2), D2.shape)
    def f(z):
        pen = 0
        for x in (z[:4], z[4:]):
            pen += 1e4 * max(0, x @ x - 1/3) + 1e4 * np.sum(np.maximum(0, np.sum((x - c3b.P) ** 2, 1) - 1))
            sc = x @ V.T; pen += 100 * max(0, sc.max() - sc[k])
        return -np.sum((z[:4] - z[4:]) ** 2) + pen
    best = (0, None)
    for st_ in range(4):
        x0 = np.r_[Y[i], Y[j]] if st_ == 0 else np.r_[Y[rng.integers(len(Y))], Y[rng.integers(len(Y))]]
        res = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 30000, 'xatol': 1e-12, 'fatol': 1e-14})
        if -res.fun > best[0]: best = (-res.fun, res.x)
    z = best[1]
    print(f'cell {k}: n={np.sum(cl==k)} sample diam {np.sqrt(D2[i,j]):.4f} refined {np.sqrt(best[0]):.4f}')
    for x in (z[:4], z[4:]):
        a = x[:2]; b = x[2:]
        print(f'     pt {np.round(x,3)} |x|^2={x@x:.4f} W-ang {np.degrees(np.arctan2(a[1],a[0])):.1f} |a| {np.linalg.norm(a):.3f} b-ang {np.degrees(np.arctan2(b[1],b[0])):.1f} |b| {np.linalg.norm(b):.3f} dist-to-contacts {np.round(np.sqrt(np.sum((x-c3b.P)**2,1)),3)}')

