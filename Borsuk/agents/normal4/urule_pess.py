# urule_pess.py -- pessimistic U-rule test: cells = maximal cells L_X(y) = {u : y-u in Omega3, |y-u-x|<=1 for all x in X}
import numpy as np, sys, os
from urule import in_U, haar
import fixed_test as ft
rng = np.random.default_rng(5); ft.rng = rng
NR = int(os.environ.get('NR','40'))
def cap_pts(c, rho, n):
    d = rng.normal(size=(n,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
    t = rho*np.sqrt(rng.random(n))[:,None]
    return np.vstack([np.cos(t)*c + np.sin(t)*d, np.cos(rho)*c + np.sin(rho)*d])
def lensX(y, X, n=600):
    s = np.linalg.norm(y); ca = (s*s + 1 - ft.r)/(2*s)
    if ca >= 1: return None
    P = cap_pts(y/s, np.arccos(ca), n)
    Z = y[None,:] - P
    ok = ft.in_omega(Z, tol=1e-12)
    for i in range(0, len(X), 400):
        Xi = X[i:i+400]
        ok &= np.all(((Z[:,None,:]-Xi[None])**2).sum(-1) <= 1 + 1e-9, 1)
    P = P[ok]
    return P if len(P) >= 2 else None
for fn in sys.argv[1:]:
    X = np.load(fn)
    L = []
    for i, y in enumerate(X):
        P = lensX(y, X)
        if P is not None: L.append((i, P))
    good = 0; worst = 0
    for t in range(NR):
        Q = haar(rng)
        bad = sum(1 for (i, P) in L if not any(in_U(P @ Q, k).all() for k in range(5)))
        good += bad == 0; worst = max(worst, bad)
    print(f'{os.path.basename(fn)}: n={len(X)} maximal cells={len(L)} good rotations {good}/{NR} worst #bad {worst}', flush=True)
