# rho_star.py -- largest cap around c inside U_k: R_k(c) = dist(c, {f_k >= 0}); rho(c) = max_k R_k(c); rho* = min_c rho(c)
import numpy as np, sys
from ufamily import V, f
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def R_k(c, k, ndir=600):
    # min over directions of the first t where f_k(exp_c(t d)) >= 0 (bisection on [0, 90deg])
    d = rng.normal(size=(ndir,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
    best = np.pi/2
    for di in d:
        lo, hi = 0.0, best
        if f(np.cos(hi)*c+np.sin(hi)*di, k) < 0: continue
        for _ in range(30):
            mid = (lo+hi)/2
            if f(np.cos(mid)*c+np.sin(mid)*di, k) >= 0: hi = mid
            else: lo = mid
        best = min(best, hi)
    return best
def rho(c, ndir=600):
    vals = [f(c,k) for k in range(5)]
    return max(R_k(c,k,ndir) for k in range(5) if vals[k] < 0)
mid12 = (V[0]+V[1])/np.linalg.norm(V[0]+V[1])
print('edge midpoint mid(v1,v2): R_k =', [round(np.degrees(R_k(mid12,k)),3) for k in (2,3,4)], flush=True)
print('vertex v1: rho =', round(np.degrees(rho(V[0],300)),3), flush=True)
# random search + local refinement for the minimum of rho(c)
best=None
C = rng.normal(size=(300,4)); C/=np.linalg.norm(C,axis=1,keepdims=True)
vals=[]
for c in C:
    vals.append((rho(c,150), tuple(c)))
vals.sort()
print('lowest rho among 300 random centres (deg):', [round(np.degrees(v[0]),2) for v in vals[:5]], flush=True)
c = np.array(vals[0][1]); cur = vals[0][0]; step = np.radians(5)
for it in range(60):
    cand = c + step*rng.normal(size=4); cand/=np.linalg.norm(cand)
    v = rho(cand,150)
    if v < cur: c, cur = cand, v
    if it % 20 == 19: step/=2
print('refined min rho (deg):', round(np.degrees(cur),3), 'at f =', np.degrees([f(c,k) for k in range(5)]).round(2), flush=True)
print('accurate rho at refined point:', round(np.degrees(rho(c,1500)),3))
