"""central_fan.py - best CENTRAL simplex fan (apex 0, rotation only) vs best general fan (open3b)."""
import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(0)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def worst(X, D, p, central):
    c = np.zeros(4) if central else p[6:10]
    cl = np.argmax((X - c) @ (V5 @ mat(p).T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
def best(X, D, central, nrand=2000, nloc=6):
    dim = 6 if central else 10
    cand = [np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.2][:dim] for _ in range(nrand)]
    vals = np.array([worst(X, D, np.r_[p, np.zeros(10 - dim)], central) for p in cand]); order = np.argsort(vals); b = vals[order[0]]
    for k in order[:nloc]:
        res = minimize(lambda p: worst(X, D, np.r_[p, np.zeros(10 - dim)], central), cand[k], method='Nelder-Mead', options={'maxiter': 2000})
        b = min(b, res.fun)
    return b
files = sys.argv[1:]
for f in files:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f); D = np.sqrt(c3b.dist2(X))
    print(f.split('/')[-1], len(X), 'central fan', round(best(X, D, True), 4), ' general fan', round(best(X, D, False), 4), flush=True)

