import numpy as np, sys
from scipy.optimize import minimize
from scipy.linalg import expm
X = np.load(sys.argv[1]); rng = np.random.default_rng(1)
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
n2 = (X * X).sum(1); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0))
def cells(p, Y=X): return np.argmax((Y - p[6:10]) @ (V5 @ mat(p).T).T, 1)
def worst(p):
    cl = cells(p); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
cand = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15] for _ in range(3000)]
vals = np.array([worst(p) for p in cand]); order = np.argsort(vals)
sols = []
for k in order[:10]:
    res = minimize(worst, cand[k], method='Nelder-Mead', options={'maxiter': 3000})
    sols.append((res.fun, res.x))
sols.sort(key=lambda t: t[0])
print('best fans:', [round(s[0], 4) for s in sols])
f, p = sols[0]; c = p[6:10]; Qv = V5 @ mat(p).T
print('apex c =', np.round(c, 4), '|c| =', round(float(np.linalg.norm(c)), 4))
print('simplex directions (rows) =', np.round(Qv, 3).tolist())
cl = cells(p)
print('contacts in cells', cl[:3].tolist(), ' cell sizes', np.bincount(cl, minlength=5).tolist())
# slack: fraction of random perturbations of the best fan with value <= 0.95, by perturbation size
for s in (0.01, 0.03, 0.1, 0.3):
    ok = 0
    for _ in range(300):
        q = p + np.r_[rng.normal(size=6) * s, rng.normal(size=4) * s * 0.3]
        ok += worst(q) <= 0.95
    print('perturbation %.2f: fraction with value <= 0.95: %.2f' % (s, ok / 300))
# how far can the apex move (fixed rotation) keeping <= 0.95
for r_ in (0.02, 0.05, 0.1, 0.2):
    ok = 0
    for _ in range(300):
        d = rng.normal(size=4); d *= r_ / np.linalg.norm(d); q = p.copy(); q[6:10] += d
        ok += worst(q) <= 0.95
    print('apex shift %.2f: fraction <= 0.95: %.2f' % (r_, ok / 300))
