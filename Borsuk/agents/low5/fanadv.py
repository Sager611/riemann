"""fanadv.py — adversary for contact-determined central simplex fans (agent low5). NUMERICAL.
Outer: hill climb over five-contact configurations at fixed r (dist(o, ∂Δ) >= d0). Inner: best fan for the outer body Omega5
(rotation Q in O(4) + apex a, warm-started; random rotations + Nelder-Mead). Maximises F(P) = min_fan max cone diameter.
Usage: fanadv.py CONF0.json steps seed [d0]  (start from CONF0's configuration; env FANADV_REGION=DRq keeps the walk inside DRq)"""
import numpy as np, sys, json, time, math
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells, rand_rot, bary0
from fd import cells_diam2
from frontier import dist_boundary, project
from scipy.optimize import minimize
from scipy.linalg import expm
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = math.sqrt(r)
steps = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); d0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
U5 = simplex_dirs(); t0 = time.time()
def skew(z):
    S = np.zeros((4, 4)); iu = np.triu_indices(4, 1); S[iu] = z; return S - S.T
def fanval(P, Q, a, ns=4, it=14, seed=3):
    w, _, _ = cells_diam2(P, r, fan_cells(U5 @ Q.T, a), None, nstart=ns, iters=it, seed=seed); return float(np.where(w < 0, 0, w).max())
def best_fan(P, warm, nrand=300, fev=300):
    cands = [(fanval(P, Q, a), Q, a) for (Q, a) in warm]
    for _ in range(nrand):
        Q = rand_rot(rng)
        if rng.uniform() < 0.5: Q[:, 0] = -Q[:, 0]
        cands.append((fanval(P, Q, np.zeros(4)), Q, np.zeros(4)))
    cands.sort(key=lambda t: t[0]); out = []
    for v0, Q0, a0 in cands[:3]:
        f = lambda z: fanval(P, expm(skew(z[:6])) @ Q0, a0 + z[6:])
        res = minimize(f, np.zeros(10), method='Nelder-Mead', options={'maxfev': fev, 'initial_simplex': np.vstack([np.zeros(10), 0.04 * np.eye(10)])})
        out.append((res.fun, expm(skew(res.x[:6])) @ Q0, a0 + res.x[6:]))
    out.sort(key=lambda t: t[0])
    return out[0][0], [(o[1], o[2]) for o in out[:2]]
import os, frontier
REG = os.environ.get('FANADV_REGION', '')
if REG: frontier.REGION = REG
def feasible(P):
    Q = ((P[:, None] - P[None]) ** 2).sum(2)
    if REG and not frontier.in_DRp(P, r): return False
    return Q.max() <= 1 and bary0(P).min() > 0 and dist_boundary(P) >= d0
v, warm = best_fan(P, []); best = (v, P.copy(), warm); sig = 0.01
for s in range(steps):
    Pn = project(best[1] + sig * rng.normal(size=P.shape), R)
    if not feasible(Pn): sig = max(sig * 0.9, 1e-3); continue
    vn, wn = best_fan(Pn, best[2])
    if vn > best[0]: best = (vn, Pn, wn); sig = min(sig * 1.2, 0.03)
    else: sig = max(sig * 0.95, 1e-3)
    print(json.dumps({'step': s, 'best': round(best[0], 5), 'sec': round(time.time() - t0)}), flush=True)
vf, wf = best_fan(best[1], best[2], nrand=3000, fev=900)
print(json.dumps({'conf': sys.argv[1], 'r': r, 'F': round(vf, 5), 'F_search': round(best[0], 5), 'd': round(dist_boundary(best[1]), 5),
                  'lam': np.round(bary0(best[1]), 5).tolist(), 'P': np.round(best[1], 10).tolist(), 'sec': round(time.time() - t0)}), flush=True)
