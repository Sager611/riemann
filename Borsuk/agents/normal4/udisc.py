# udisc.py -- failure fractions of 2-dim discs (spherical caps inside a 2-sphere through the centre) for the U-family
import numpy as np, sys
from urule import in_U
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def fits_any(P): return any(in_U(P, k).all() for k in range(5))
def disc_pts(c, e1, e2, rho, n=120):
    th = rng.random(n)*2*np.pi; t = rho*np.sqrt(rng.random(n))
    d = np.cos(th)[:,None]*e1 + np.sin(th)[:,None]*e2
    th2 = np.linspace(0, 2*np.pi, 48, endpoint=False); d2 = np.cos(th2)[:,None]*e1 + np.sin(th2)[:,None]*e2
    return np.vstack([np.cos(t)[:,None]*c + np.sin(t)[:,None]*d, np.cos(rho)*c + np.sin(rho)*d2])
N = 4000
for rho in [24.5, 26, 28, 30]:
    bad = 0
    for _ in range(N):
        c = rng.normal(size=4); c /= np.linalg.norm(c)
        E = rng.normal(size=(2,4)); E -= np.outer(E@c, c); q, _ = np.linalg.qr(E.T); e1, e2 = q[:,0], q[:,1]
        if not fits_any(disc_pts(c, e1, e2, np.radians(rho))): bad += 1
    print(f'discs radius {rho}: bad fraction {bad/N:.4f}', flush=True)
