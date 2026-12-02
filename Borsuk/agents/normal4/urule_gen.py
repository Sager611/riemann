# urule_gen.py -- U-rule on general finite diameter-1 sets centred at 0 (any r, any contact type)
# optimistic cells: partner hulls (+ yhat on the circumsphere); pessimistic: L_X(y) = {u : |y-u| <= R, |y-u-x| <= 1 for x in X}
import numpy as np, sys, os
from urule import in_U, haar, cells_of, cell_samples
rng = np.random.default_rng(7)
NR = int(os.environ.get('NR','60'))
def cap_pts(c, rho, n):
    d = rng.normal(size=(n,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
    t = rho*np.sqrt(rng.random(n))[:,None]
    return np.vstack([np.cos(t)*c + np.sin(t)*d, np.cos(rho)*c + np.sin(rho)*d])
def lensX(y, X, r, n=600):
    s = np.linalg.norm(y); ca = (s*s + 1 - r)/(2*s)
    if ca >= 1: return None
    P = cap_pts(y/s, np.arccos(ca), n); Z = y[None,:] - P
    ok = (Z*Z).sum(1) <= r + 1e-12
    ok &= np.all(((Z[:,None,:]-X[None])**2).sum(-1) <= 1 + 1e-9, 1)
    P = P[ok]; return P if len(P) >= 2 else None
def fits_any(P): return any(in_U(P, k).all() for k in range(5))
for fn in sys.argv[1:]:
    X = np.load(fn); r = float(np.max((X*X).sum(1)))
    opt = [S for _, S in [(i, cell_samples(g, rng, 30)) for i, g in cells_of(X, r=r)]]
    pes = [L for L in (lensX(y, X, r) for y in X) if L is not None]
    go = gp = 0
    for t in range(NR):
        Q = haar(rng)
        go += all(fits_any(S @ Q) for S in opt)
        gp += all(fits_any(L @ Q) for L in pes)
    print(f'{os.path.basename(fn)}: r={r:.4f} alpha_R={np.degrees(np.arccos(1/(2*np.sqrt(r)))):.2f} n={len(X)} cells opt={len(opt)} pes={len(pes)}: good rotations optimistic {go}/{NR}, pessimistic {gp}/{NR}', flush=True)
