# ufamily.py -- the maximal family U_k = {x : d(x,T_k) < d(-x,T_k)} for the regular simplex cells T_k
import numpy as np
from scipy.optimize import nnls
E = np.eye(5) - 1/5; U_,S_,Vt_ = np.linalg.svd(E); V = U_[:,:4]*np.sqrt(S_[:4]); V /= np.linalg.norm(V,axis=1,keepdims=True)
GEN = [np.array([V[m] for m in range(5) if m != k]).T for k in range(5)]   # T_k = cone(v_m, m != k)
def dist_T(x, k):
    lam, res = nnls(GEN[k], x)
    p = GEN[k] @ lam; n = np.linalg.norm(p)
    if n < 1e-12: return np.pi/2 + 0.0  # >= 90 deg (cone in a half-space)
    return np.arccos(np.clip(n, -1, 1))
def f(x, k): return dist_T(x, k) - dist_T(-x, k)
def fvec(x): return np.array([f(x,k) for k in range(5)])
if __name__ == '__main__':
    rng = np.random.default_rng(0)
    # sanity: at v_1, at -v_1 (incenter of T_1), at edge midpoint normalized(v1+v2)
    for name, x in [('v1', V[0]), ('-v1', -V[0]), ('mid(v1,v2)', (V[0]+V[1])/np.linalg.norm(V[0]+V[1]))]:
        print(name, np.degrees(fvec(x)).round(2))
    # bad caps: cap(c, rho) fits no U_k  <=> for all k max over cap f_k >= 0 ; sample cap boundary+interior
    def cap_pts(c, rho, n=200):
        d = rng.normal(size=(n,4)); d -= np.outer(d@c, c); d /= np.linalg.norm(d,axis=1,keepdims=True)
        t = rho*np.sqrt(rng.random(n))[:,None]
        P = np.cos(t)*c + np.sin(t)*d
        return np.vstack([P, np.cos(rho)*c + np.sin(rho)*d])
    for rho_deg in [10, 15, 20, 24, 30]:
        rho = np.radians(rho_deg); nbad = 0; N = 400
        C = rng.normal(size=(N,4)); C /= np.linalg.norm(C,axis=1,keepdims=True)
        for c in C:
            P = cap_pts(c, rho, 120)
            F = np.array([[f(x,k) for k in range(5)] for x in P])
            if np.all(F.max(0) >= 0): nbad += 1
        print(f'rho={rho_deg}: fraction of centres whose {rho_deg}-cap fits no U_k: {nbad/N:.3f}')
