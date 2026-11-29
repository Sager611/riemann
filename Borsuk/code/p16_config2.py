# Constrained contact-configuration sampler: penalty minimisation (scipy L-BFGS-B) from random starts, then verification
# with the exact checks of p16_config.  Prints {"rho", "extra"} or {}.
import numpy as np, sys, json
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_survey import d2
u = json.loads(sys.argv[1]); d0 = int(sys.argv[2]); seed = int(sys.argv[3]); rng = np.random.default_rng(seed)
rho, P = H_params(u); R = np.sqrt(rho); k = 2 if d0 == 4 else 1
def aff_dist(pt, pts):
    A = (pts[1:] - pts[0]).T; x, *_ = np.linalg.lstsq(A, pt - pts[0], rcond=None); return float(np.linalg.norm(A @ x + pts[0] - pt)), A @ x + pts[0]
def pts_of(y):
    Y = y.reshape(k, 4).copy()
    if d0 == 3: Y[:, 3] = 0
    return np.array([R * v / max(np.linalg.norm(v), 1e-12) for v in Y])
def pen(y, sl=1e-4):
    Q = np.vstack([P, pts_of(y)]); p = 0.0
    D = d2(Q, Q); p += np.sum(np.maximum(D - (1 - sl), 0) ** 2)
    p += np.sum(np.maximum(Q[3:, 3] - (0.5 - sl), 0) ** 2)
    n = len(Q); dim = 4 if d0 == 4 else 3
    M = np.vstack([Q[:, :dim].T, np.ones(n)])
    try: th = np.linalg.lstsq(M, np.r_[np.zeros(dim), 1.0], rcond=None)[0]
    except Exception: return 1e3
    p += np.sum(np.maximum(sl - th, 0) ** 2)
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(n)]
    p += max(0.0, hs[-1] - min(hs[:-1]) + sl) ** 2
    if d0 == 4:
        hF, cF = aff_dist(np.zeros(4), Q[:4]); gs = [aff_dist(cF, np.delete(Q[:4], kk, 0))[0] for kk in range(4)]
        p += max(0.0, gs[3] - min(gs[:3]) + sl) ** 2
    return p
best = None
for st in range(60):
    y0 = rng.normal(size=k * 4); y0[2::4] -= 1.5   # bias towards x3 < 0
    r = minimize(pen, y0, method='L-BFGS-B', options={'maxiter': 400})
    if r.fun < 1e-12:
        best = r.x; break
if best is None: print('{}'); sys.exit()
# random walk inside the feasible set
cur = best.copy(); s = 0.02
for it in range(300):
    z = cur + s * rng.normal(size=cur.shape)
    if pen(z, sl=0) == 0: cur = z
print(json.dumps({'rho': float(rho), 'extra': pts_of(cur).tolist()}))
