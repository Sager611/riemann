"""genpow2.py — local improvement of the best regular simplex fan inside the family of GENERAL 5-cell power diagrams (agent low5).
NUMERICAL. Start: fanopt's best fan (Q, apex a) for CONF, read from FAN.jsonl: f_i(x) = <x, V_i> - <a, V_i>, V = U5 Q^T.
Usage: genpow2.py CONF.json FAN.jsonl MAXFEV NRESTART seed"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from fd import cells_diam2
from geom5 import simplex_dirs
from scipy.optimize import minimize
CONF = sys.argv[1]; J = json.load(open(CONF)); P = np.array(J['P']); r = float(J['r']); MF = int(sys.argv[3]); NRS = int(sys.argv[4])
rng = np.random.default_rng(int(sys.argv[5])); t0 = time.time()
fan = [json.loads(l) for l in open(sys.argv[2]) if l.startswith('{') and json.loads(l).get('conf') == CONF][-1]
Q = np.array(fan['Q']); a = np.array(fan.get('a', [0, 0, 0, 0])); V = simplex_dirs() @ Q.T; c = -(V @ a)
def cells(V, c):
    return [(np.array([V[j] - V[i] for j in range(5) if j != i]), np.array([c[i] - c[j] for j in range(5) if j != i])) for i in range(5)]
dirs = [[] for _ in range(5)]
def F(z, final=False, seed=5):
    V = np.vstack([np.zeros(4), z[:16].reshape(4, 4)]); c = np.r_[0.0, z[16:20]]
    k = 4; U0 = np.zeros((5, k, 4))
    for i in range(5):
        for j, u in enumerate(dirs[i][-k:]): U0[i, j] = u
    wd, xp, xm = cells_diam2(P, r, cells(V, c), U0, nstart=(32 if final else 6), iters=(40 if final else 18), seed=(seed + 18 if final else seed))
    wd = np.where(wd < 0, 0, wd)
    for i in range(5):
        v = xp[i] - xm[i]; nv = np.linalg.norm(v)
        if nv > 0.85: dirs[i].append(v / nv)
    return float(wd.max())
def enc(V, c):
    V = V - V[0]; c = c - c[0]; s = np.abs(V).max(); return np.r_[(V[1:] / s).ravel(), c[1:] / s]
z = enc(V, c); f_start = F(z, final=True); best = (f_start, z); hist = []
for k in range(NRS + 1):
    z0 = best[1] if k == 0 else best[1] + rng.normal(scale=0.01, size=20)
    res = minimize(F, z0, method='Nelder-Mead', options={'maxfev': MF, 'xatol': 1e-7, 'fatol': 1e-8, 'adaptive': True, 'initial_simplex': np.vstack([z0, z0 + 0.01 * np.eye(20)])})
    vf = F(res.x, final=True); hist.append(round(vf, 5))
    if vf < best[0]: best = (vf, res.x)
vcheck = F(best[1], final=True, seed=77)
print(json.dumps({'conf': CONF, 'r': r, 'regular_fan_reported': fan['best'], 'regular_fan_recomputed': round(f_start, 5), 'general_best': round(best[0], 5), 'general_recheck_seed77': round(vcheck, 5), 'hist': hist, 'z': [round(float(t), 7) for t in best[1]], 'sec': round(time.time() - t0)}))
