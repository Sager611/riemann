# ufixed_opt.py -- optimise the rotation Q of the U-family to minimise the fraction of crux lenses L(y) that fit no U_k(Q)
import numpy as np, sys, os, time
from urule import in_U, haar
import fixed_test as ft
rng = np.random.default_rng(int(os.environ.get('SEED','1'))); ft.rng = rng
NY = int(os.environ.get('NY','1500'))
def cap_pts(c, rho, n):
    d = rng.normal(size=(n,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
    t = rho*np.sqrt(rng.random(n))[:,None]
    return np.vstack([np.cos(t)*c + np.sin(t)*d, np.cos(rho)*c + np.sin(rho)*d])
def lens(y, n=250):
    s = np.linalg.norm(y); ca = (s*s + 1 - ft.r)/(2*s)
    if ca >= 1: return None
    P = cap_pts(y/s, np.arccos(ca), n); ok = ft.in_omega(y[None,:] - P); P = P[ok]
    return P if len(P) >= 2 else None
Ys = np.vstack([ft.P, ft.sample_sphere(NY//3), ft.sample_contact_spheres(NY//3), ft.sample_shell(NY//3, 0.25)])
L = [l for l in (lens(y) for y in Ys) if l is not None]
# include the exact contact caps
for k in range(3): L.append(cap_pts(ft.Ph[k], np.radians(30), 300))
sizes = np.array([len(l) for l in L]); allP = np.vstack(L); idx = np.repeat(np.arange(len(L)), sizes)
def nbad(Q):
    Y = allP @ Q; fit = np.zeros(len(L), bool)
    for k in range(5):
        ok = in_U(Y, k); okc = np.bincount(idx, weights=~ok, minlength=len(L)) == 0; fit |= okc
    return int((~fit).sum())
t0 = time.time()
best = (10**9, None)
for t in range(int(os.environ.get('NR','200'))):
    Q = haar(rng); b = nbad(Q)
    if b < best[0]: best = (b, Q)
print(f'lenses {len(L)}; best random rotation: {best[0]} failing ({time.time()-t0:.0f}s)', flush=True)
Q, cur = best[1], best[0]; step = 0.15
for it in range(int(os.environ.get('NIT','600'))):
    if cur == 0: break
    A = rng.normal(size=(4,4))*step; A = A - A.T
    Qn, Rm = np.linalg.qr(Q @ (np.eye(4) + A + A@A/2)); Qn = Qn*np.sign(np.diag(Rm))
    b = nbad(Qn)
    if b <= cur: Q, cur = Qn, b
    if it % 150 == 149: step /= 2
print(f'after local search: {cur} failing of {len(L)} ({time.time()-t0:.0f}s)', flush=True)
np.save(f'ufixed_Q_s{os.environ.get("SEED","1")}.npy', Q)
# validate on fresh lenses
Ys2 = np.vstack([ft.sample_sphere(1000), ft.sample_contact_spheres(1000), ft.sample_shell(1000, 0.25)])
L2 = [l for l in (lens(y) for y in Ys2) if l is not None]
bad2 = sum(1 for l in L2 if not any(in_U(l @ Q, k).all() for k in range(5)))
print(f'fresh validation: {bad2} of {len(L2)} lenses fail', flush=True)
