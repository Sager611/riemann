"""sdp_rscan.py (agent geo5): for one system, max over lam of the dimension-free SDP slack t at fixed r values (Nelder-Mead, starts).
Usage: sdp_rscan.py FILE IDX r1,r2,...  [MU]"""
import sys, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
fn, idx = sys.argv[1], int(sys.argv[2]); rs = [float(x) for x in sys.argv[3].split(',')]
R = [json.loads(l) for l in open(fn)]
rec = [x for x in R if x.get('idx', -1) == idx][0] if 'idx' in R[0] else R[idx]
rng = np.random.default_rng(0)
for r in rs:
    def f(p):
        lam = np.exp(p); lam = lam / lam.sum()
        st, t, G, rho = sdp_max_t(rec, 0.99, lam, np.zeros(5), r, r)
        return -(t if t is not None else -1)
    best = None
    for s in range(4):
        p0 = np.log(rng.dirichlet(np.ones(5) * 3))
        res = minimize(f, p0, method='Nelder-Mead', options={'maxiter': 250, 'xatol': 1e-4, 'fatol': 1e-6})
        if best is None or res.fun < best.fun: best = res
    lam = np.exp(best.x); lam /= lam.sum()
    print('r %.4f max sdp t %.5f lam %s' % (r, -best.fun, np.round(lam, 3)), flush=True)

