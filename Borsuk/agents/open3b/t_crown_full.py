import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
exec(open('Borsuk/agents/open3b/t_crown.py').read().split('for eps, s in')[0])
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(0)
E = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def worst(X, D, p):
    cl = np.argmax((X - p[6:10]) @ (V5 @ mat(p).T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
# power diagram: 5 affine functionals (A_i, h_i): 25 params
def worstpow(X, D, p):
    A = p[:20].reshape(5, 4); h = p[20:25]; cl = np.argmax(X @ A.T + h, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
X = build(0.1, 0.25); D = np.sqrt(c3b.dist2(X))
best = (9, None)
for it in range(20000):
    pr = np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.2]
    w = worst(X, D, pr)
    if w < best[0]: best = (w, pr)
for rep in range(5):
    res = minimize(lambda p: worst(X, D, p), best[1] + rng.normal(size=10) * 0.05 * rep, method='Nelder-Mead', options={'maxiter': 4000})
    if res.fun < best[0]: best = (res.fun, res.x)
print('full simplex fans on crown+triple (15 pts): best', round(best[0], 4))
bestp = (9, None)
for it in range(40000):
    pr = rng.normal(size=25)
    w = worstpow(X, D, pr)
    if w < bestp[0]: bestp = (w, pr)
for rep in range(5):
    res = minimize(lambda p: worstpow(X, D, p), bestp[1] + rng.normal(size=25) * 0.05 * rep, method='Nelder-Mead', options={'maxiter': 6000})
    if res.fun < bestp[0]: bestp = (res.fun, res.x)
print('power diagrams (affine max, 25 params): best', round(bestp[0], 4))
t, col = c3b.max_margin(X, 0.5, 1.0, 14); print('optimal beta5', round(t, 4))

