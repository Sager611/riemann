"""sdp_rscan2.py (agent geo5): max over lam of the dimension-free SDP slack at fixed r, Nelder-Mead started from given lam (+ jitter).
Usage: sdp_rscan2.py FILE IDX r1,r2,... lam0,lam1,lam2,lam3,lam4"""
import sys, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
fn, idx = sys.argv[1], int(sys.argv[2]); rs = [float(x) for x in sys.argv[3].split(',')]; lam0 = np.array([float(x) for x in sys.argv[4].split(',')])
R = [json.loads(l) for l in open(fn)]
rec = [x for x in R if x.get('idx', -1) == idx][0] if 'idx' in R[0] else R[idx]
rng = np.random.default_rng(1)
for r in rs:
    def f(p):
        lam = np.exp(p); lam = lam / lam.sum()
        st, t, G, rho = sdp_max_t(rec, 0.99, lam, np.zeros(5), r, r)
        return -(t if t is not None else -1)
    best = None
    for s in range(3):
        l0 = lam0 * np.exp(rng.normal(scale=0.03 * s, size=5)); l0 = np.minimum(l0, 1 - 2 * r - 1e-4); l0 /= l0.sum()
        res = minimize(f, np.log(l0), method='Nelder-Mead', options={'maxiter': 200, 'xatol': 1e-5, 'fatol': 1e-7})
        if best is None or res.fun < best.fun: best = res
    lam = np.exp(best.x); lam /= lam.sum()
    print('r %.4f max sdp t %.6f lam %s' % (r, -best.fun, np.round(lam, 4)), flush=True)

