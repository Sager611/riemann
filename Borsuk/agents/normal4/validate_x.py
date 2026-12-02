# validate_x.py SET.npy : check xconf's NNLS-LDP conflict test (eps = 0) against SLSQP feasibility on random pairs
import numpy as np, sys
from scipy.optimize import minimize
import importlib.util
r = 1/3; R = np.sqrt(r)
X = np.load(sys.argv[1]); n = len(X)
spec = importlib.util.spec_from_file_location('xc', 'xconf_lib.py'); xc = importlib.util.module_from_spec(spec); spec.loader.exec_module(xc)
rng = np.random.default_rng(5)
Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
I, J = np.nonzero(np.triu(Dm >= 2 - 2 * R - 1e-9, 1))
sel = rng.choice(len(I), size=min(150, len(I)), replace=False)
agree = dis = 0; worst = []
for t in sel:
    i, j = I[t], J[t]
    A1, b1 = xc.rows_minus(X, X[i], r); A2, b2 = xc.rows_plus(X, X[j], r, 0.0)
    A = np.vstack([A1, A2]); b = np.concatenate([b1, b2])
    v = xc.ldp(A, b) <= 1 + 1e-9
    # SLSQP: maximise t s.t. A u - b >= t, |u| = 1
    best = -np.inf
    for k in range(12):
        u0 = rng.normal(size=4); u0 /= np.linalg.norm(u0)
        if k < 6: u0 = (X[i] - X[j]); u0 = u0 / np.linalg.norm(u0) + 0.3 * rng.normal(size=4); u0 /= np.linalg.norm(u0)
        f = lambda z: -z[4]
        cons = [{'type': 'ineq', 'fun': lambda z: A @ z[:4] - b - z[4]}, {'type': 'eq', 'fun': lambda z: z[:4] @ z[:4] - 1}]
        o = minimize(f, np.r_[u0, -1.0], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        if o.success: best = max(best, o.x[4])
    w = best >= -1e-7
    if v == w: agree += 1
    else: dis += 1; worst.append((int(i), int(j), bool(v), float(best)))
print('agree', agree, 'disagree', dis, worst[:10])
