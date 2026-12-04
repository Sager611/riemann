import json, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
R = [json.loads(l) for l in open('enum/real_m5_k5.jsonl')]
idxs = [int(a) for a in sys.argv[1].split(',')]
def f(p, rec):
    lam = np.abs(p[:5]); lam = lam / lam.sum(); r = 0.3 + 0.075 / (1 + np.exp(-p[5]))
    st, t, G, rho = sdp_max_t(rec, 0.99, lam, np.zeros(5), r, r)
    return -(t if t is not None else -1)
for idx in idxs:
    rec = [r for r in R if r['idx'] == idx][0]
    lam = np.array(rec['lam']); r0 = rec['r']
    best = None
    rng = np.random.default_rng(idx)
    for s in range(6):
        p0 = np.r_[lam + (rng.uniform(0, 0.1, 5) if s else 0), np.log((r0 - 0.3 + 1e-3) / (0.375 - r0 + 1e-3)) + (rng.normal() if s else 0)]
        res = minimize(f, p0, args=(rec,), method='Nelder-Mead', options={'maxiter': 300, 'xatol': 1e-4, 'fatol': 1e-6})
        if best is None or res.fun < best.fun: best = res
    p = best.x; lam = np.abs(p[:5]); lam /= lam.sum(); r = 0.3 + 0.075 / (1 + np.exp(-p[5]))
    print(idx, rec['k'], rec['F'], rec['edges'], 'num t %.4f' % rec['best_t'], 'max sdp t %.5f' % -best.fun, 'lam', np.round(lam, 3), 'r %.4f' % r, flush=True)

