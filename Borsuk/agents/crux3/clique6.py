#!/usr/bin/env python3
"""clique6.py (agent crux3): max t such that an Open4-regime finite set (4 contacts on S(0,R), 0 strictly inside their tetrahedron,
R^2 in [0.3, 0.369), all other points strictly inside the ball, diameter <= 1) contains 6 points pairwise at distance >= t
(K6 in the far graph at t  =>  not 5-colourable  =>  Open4Fin(0.369, 1 - t) fails).  Variant A: the 6 points are the 4 contacts + 2
interior points; variant B: 6 interior points + 4 contacts.  Multistart SLSQP.  Usage: clique6.py A|B NSTART SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
V = sys.argv[1]; NST = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
nx = 2 if V == 'A' else 6
def unpack(w):
    R2 = w[0]; Q = w[1:17].reshape(4, 4); X = w[17:17 + 4 * nx].reshape(nx, 4); lam = w[17 + 4 * nx:21 + 4 * nx]; t = w[-1]
    return R2, Q, X, lam, t
def cons(w):
    R2, Q, X, lam, t = unpack(w); P = np.vstack([Q, X]); n = len(P)
    D2 = ((P[:, None] - P[None]) ** 2).sum(-1); iu = np.triu_indices(n, 1)
    C = [1 - D2[iu]]                                                     # diameter <= 1
    clique = list(range(4)) + [4, 5] if V == 'A' else list(range(4, 10))
    C.append(np.array([D2[a, b] - t * t for a in clique for b in clique if a < b]))
    C.append(R2 - (X * X).sum(1) - 1e-4)                                # interior points strictly inside
    C.append(np.r_[R2 - 0.3, 0.369 - 1e-4 - R2, lam - 0.02])
    return np.concatenate(C)
def eqs(w):
    R2, Q, X, lam, t = unpack(w)
    return np.r_[(Q * Q).sum(1) - R2, lam @ Q, lam.sum() - 1]
best = None
for s in range(NST):
    R2 = rng.uniform(0.3, 0.369); Q = rng.normal(size=(4, 4)); Q *= np.sqrt(R2) / np.linalg.norm(Q, axis=1, keepdims=True)
    X = rng.normal(size=(nx, 4)) * 0.3; lam = np.full(4, 0.25)
    w0 = np.r_[R2, Q.ravel(), X.ravel(), lam, 0.5]
    res = minimize(lambda w: -w[-1], w0, constraints=[{'type': 'ineq', 'fun': cons}, {'type': 'eq', 'fun': eqs}], method='SLSQP',
                   options={'maxiter': 2000, 'ftol': 1e-12})
    if res.success and np.min(cons(res.x)) > -1e-9 and np.max(np.abs(eqs(res.x))) < 1e-9:
        if best is None or res.x[-1] > best[-1]: best = res.x.copy()
if best is not None:
    R2, Q, X, lam, t = unpack(best)
    print(json.dumps({'variant': V, 't': float(t), 'R2': float(R2), 'lam': lam.round(4).tolist(), 'Q': Q.tolist(), 'X': X.tolist()}))
else: print('none')
