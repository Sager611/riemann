"""fanopt5.py — best central simplex fan for the OUTER body Omega5 of one five-contact configuration (agent low5). NUMERICAL.
Rotation Q (6 params, expm of skew around a base rotation), apex o (APEX=0) or free apex (APEX=1, 4 more params).
Value = max over the five cones of diam(Omega5 ∩ cone). Usage: fanopt5.py CONF.json APEX NRAND NREF SEED"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells, rand_rot
from fd import cells_diam2
from scipy.optimize import minimize
from scipy.linalg import expm
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']
APEX = int(sys.argv[2]); NR = int(sys.argv[3]); NREF = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
U5 = simplex_dirs(); t0 = time.time()
def skew(z):
    S = np.zeros((4, 4)); iu = np.triu_indices(4, 1); S[iu] = z; return S - S.T
class Ev:
    def __init__(self): self.dirs = [[] for _ in range(5)]
    def __call__(self, Q, a, ns=4, it=14, seed=3, final=False):
        k = 3; U0 = np.zeros((5, k, 4))
        for i in range(5):
            for j, u in enumerate(self.dirs[i][-k:]): U0[i, j] = u
        w, xp, xm = cells_diam2(P, r, fan_cells(U5 @ Q.T, a), U0, nstart=(24 if final else ns), iters=(30 if final else it), seed=seed)
        w = np.where(w < 0, 0, w)
        for i in range(5):
            v = xp[i] - xm[i]; nv = np.linalg.norm(v)
            if nv > 0.9: self.dirs[i].append(v / nv)
        return float(w.max())
ev = Ev(); cands = []
for s in range(NR):
    Q = rand_rot(rng)
    if rng.uniform() < 0.5: Q[:, 0] = -Q[:, 0]          # both components of O(4)
    cands.append((ev(Q, np.zeros(4)), Q))
cands.sort(key=lambda t: t[0])
best = (9, None, None)
for v0, Q0 in cands[:NREF]:
    npar = 10 if APEX else 6
    f = lambda z: ev(expm(skew(z[:6])) @ Q0, (z[6:10] if APEX else np.zeros(4)))
    res = minimize(f, np.zeros(npar), method='Nelder-Mead', options={'maxfev': 700, 'initial_simplex': np.vstack([np.zeros(npar), 0.04 * np.eye(npar)])})
    Q = expm(skew(res.x[:6])) @ Q0; a = res.x[6:10] if APEX else np.zeros(4)
    v = ev(Q, a, final=True, seed=17)
    if v < best[0]: best = (v, Q, a)
print(json.dumps({'conf': sys.argv[1], 'apex_free': APEX, 'best_random': round(cands[0][0], 5), 'best': round(best[0], 5),
                  'Q': best[1].tolist(), 'a': np.asarray(best[2]).tolist(), 'sec': round(time.time() - t0, 1)}), flush=True)
