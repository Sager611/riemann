r"""real_nodiam.py - true-geometry realisation of a residual configuration WITHOUT the diameter constraints (edges + Ω3 + cells +
|b| >= 1/4 only; |b_i| = s(u_i) is optimal for edges).  Variables u_i in W, φ_i.  Max slack t over edges (SLSQP, random starts).
Usage: real_nodiam.py JSON INDEX NSTART SEED"""
import sys, json, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); c = J[int(sys.argv[2])]; NST, SEED = int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
T2 = 0.998001; ang = np.radians([90, 210, 330]); P = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
pts = c['points']; E = [tuple(e) for e in c['edges']]; n = len(pts); cells = [p[1] for p in pts]
def s2(u): return np.minimum(1 / 3 - (u ** 2).sum(-1), np.min(1 - ((u[..., None, :] - P) ** 2).sum(-1), -1))
def cons(v):
    u = v[:2 * n].reshape(n, 2); ph = v[2 * n:3 * n]; t = v[-1]; S2 = s2(u); out = [S2 - 1 / 16]
    for k in range(3):
        for q in range(3):
            if q != k:
                msk = np.array(cells) == k
                out.append(((u @ (P[k] - P[q])))[msk])
    S = np.sqrt(np.maximum(S2, 1e-12)); I = np.array([e[0] for e in E]); Jx = np.array([e[1] for e in E])
    F = ((u[I] - u[Jx]) ** 2).sum(1) + S2[I] + S2[Jx] - 2 * S[I] * S[Jx] * np.cos(ph[I] - ph[Jx])
    out.append(F - T2 - t)
    return np.concatenate([np.atleast_1d(o) for o in out])
best = -9; bv = None
for s in range(NST):
    u0 = np.array([P[k] * rng.uniform(0.3, 0.9) for k in cells]); ph0 = np.radians([p[0] for p in pts]) + rng.normal(scale=0.1, size=n)
    v = np.r_[u0.ravel(), ph0, -0.1]
    r = minimize(lambda w: -w[-1], v, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-12})
    if cons(r.x).min() > -1e-8 and r.x[-1] > best: best, bv = r.x[-1], r.x
print(f'#{sys.argv[2]}: {n} pts {len(E)} edges: best edge slack WITHOUT diameter constraints = {best:.5f}')
if bv is not None:
    u = bv[:2 * n].reshape(n, 2); print('  |u| range', np.round(np.sqrt((u ** 2).sum(1)).min(), 3), np.round(np.sqrt((u ** 2).sum(1)).max(), 3))
