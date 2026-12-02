# ubad.py -- how often do cells fail the U-family: 60-degree arcs, 30-degree caps, crux lenses L(y)
import numpy as np, sys
from urule import in_U, haar
import fixed_test as ft
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0); ft.rng = rng
def fits_any(P):
    return any(in_U(P, k).all() for k in range(5))
def arc_pts(c, d, half, n=25):
    t = np.linspace(-half, half, n)[:,None]; return np.cos(t)*c + np.sin(t)*d
def cap_pts(c, rho, n=150):
    d = rng.normal(size=(n,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
    t = rho*np.sqrt(rng.random(n))[:,None]
    return np.vstack([np.cos(t)*c + np.sin(t)*d, np.cos(rho)*c + np.sin(rho)*d])
N = 3000
for half in [24, 26, 28, 30]:
    bad = 0
    for _ in range(N):
        c = rng.normal(size=4); c/=np.linalg.norm(c); d = rng.normal(size=4); d -= (d@c)*c; d/=np.linalg.norm(d)
        if not fits_any(arc_pts(c, d, np.radians(half))): bad += 1
    print(f'arcs of half-length {half}: bad fraction {bad/N:.4f}', flush=True)
for rho in [26, 28, 30]:
    bad = 0; M = 1500
    for _ in range(M):
        c = rng.normal(size=4); c/=np.linalg.norm(c)
        if not fits_any(cap_pts(c, np.radians(rho))): bad += 1
    print(f'caps of radius {rho}: bad fraction {bad/M:.4f}', flush=True)
# crux lenses L(y): y on circumsphere zone / contact spheres / shell; lens sampled by rejection in cap(yhat, alpha)
def lens_pts(y, n=400):
    s = np.linalg.norm(y); yh = y/s
    ca = (s*s + 1 - ft.r)/(2*s)
    if ca >= 1: return None
    al = np.arccos(ca)
    P = cap_pts(yh, al, 3*n)
    ok = ft.in_omega(y[None,:] - P)
    P = P[ok]
    return P if len(P) >= 2 else None
Ys = np.vstack([ft.sample_sphere(300), ft.sample_contact_spheres(300), ft.sample_shell(300, 0.25)])
lenses = [L for L in (lens_pts(y) for y in Ys) if L is not None]
print('lenses', len(lenses), flush=True)
for t in range(5):
    Q = haar(rng); bad = sum(1 for L in lenses if not fits_any(L @ Q))
    print(f'random rotation {t}: lenses fitting no U_k: {bad}/{len(lenses)}', flush=True)
