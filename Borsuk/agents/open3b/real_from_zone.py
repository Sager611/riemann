r"""real_from_zone.py - true-geometry realisation attempt of a residual configuration started from a CP-SAT zone solution
(zone_cp.py SAVESOL): u_i sampled in its zone, φ_i = the grid angle.  Stage 1: edges + Ω3 + cells + |b| >= 1/4, |b_i| = s(u_i), no
diameter (max edge slack).  Stage 2 (if stage 1 > 0): free b_i in R^2 with all constraints incl. diameter <= 1 (max slack on edges and
diameter).  Usage: real_from_zone.py CONFIG.json SOL.json NSTART SEED"""
import sys, json, itertools
import numpy as np
from scipy.optimize import minimize
c = json.load(open(sys.argv[1]))[0]; sol = json.load(open(sys.argv[2]))[0]; NST, SEED = int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(SEED); T2 = 0.998001
ang = np.radians([90, 210, 330]); P = np.c_[np.sqrt(1 / 3) * np.cos(ang), np.sqrt(1 / 3) * np.sin(ang)]
pts = c['points']; E = [tuple(e) for e in c['edges']]; n = len(pts); cells = [p[1] for p in pts]
I = np.array([e[0] for e in E]); Jx = np.array([e[1] for e in E])
def s2(u): return np.minimum(1 / 3 - (u ** 2).sum(-1), np.min(1 - ((u[..., None, :] - P) ** 2).sum(-1), -1))
def cellcons(u):
    out = []
    for i in range(n):
        k = cells[i]
        for q in range(3):
            if q != k: out.append(u[i] @ (P[k] - P[q]))
    return np.array(out)
def cons1(v):
    u = v[:2 * n].reshape(n, 2); ph = v[2 * n:3 * n]; t = v[-1]; S2 = s2(u); S = np.sqrt(np.maximum(S2, 1e-12))
    F = ((u[I] - u[Jx]) ** 2).sum(1) + S2[I] + S2[Jx] - 2 * S[I] * S[Jx] * np.cos(ph[I] - ph[Jx])
    return np.concatenate([S2 - 1 / 16, cellcons(u), F - T2 - t])
best1 = (-9, None)
for s in range(NST):
    u0 = np.array([np.array(sol['zone_pts'][str(z)])[rng.integers(len(sol['zone_pts'][str(z)]))] for z in sol['zones']])
    v = np.r_[u0.ravel(), np.radians(sol['phi']), -0.05]
    r = minimize(lambda w: -w[-1], v, constraints=[{'type': 'ineq', 'fun': cons1}], method='SLSQP', options={'maxiter': 4000, 'ftol': 1e-13})
    if cons1(r.x).min() > -1e-8 and r.x[-1] > best1[0]: best1 = (r.x[-1], r.x)
print(f'{c["src"]}: stage 1 (no diameter) best edge slack {best1[0]:.5f}', flush=True)
if best1[1] is not None:
    v1 = best1[1]; u = v1[:2 * n].reshape(n, 2); ph = v1[2 * n:3 * n]; S = np.sqrt(np.maximum(s2(u), 1e-12))
    X0 = np.c_[u, S * np.cos(ph), S * np.sin(ph)]
    D = ((X0[:, None] - X0[None]) ** 2).sum(-1); iu = np.triu_indices(n, 1)
    print('  stage-1 point set: max pair distance^2 %.5f (diameter constraint %s)' % (D[iu].max(), 'violated' if D[iu].max() > 1 else 'holds'), flush=True)
    PP = np.c_[P, np.zeros((3, 2))]
    def cons2(w):
        X = w[:-1].reshape(n, 4); t = w[-1]; out = []
        out.append(1 / 3 - (X ** 2).sum(1)); out.append((1 - ((X[:, None] - PP[None]) ** 2).sum(-1)).ravel())
        out.append((X[:, 2:] ** 2).sum(1) - 1 / 16); out.append(cellcons(X[:, :2]))
        DD = ((X[:, None] - X[None]) ** 2).sum(-1); out.append(1 - DD[iu] - t); out.append(DD[I, Jx] - T2 - t)
        return np.concatenate(out)
    r = minimize(lambda w: -w[-1], np.r_[X0.ravel(), -0.05], constraints=[{'type': 'ineq', 'fun': cons2}], method='SLSQP', options={'maxiter': 4000, 'ftol': 1e-13})
    ok = cons2(r.x).min() > -1e-8
    print(f'  stage 2 (all constraints incl. diameter) slack {r.x[-1]:.5f} feasible={ok}' + ('  REALISED' if ok and r.x[-1] > 0 else ''), flush=True)
    if ok and r.x[-1] > 0: np.save(f'Borsuk/agents/open3b/out/zreal_{c["src"].replace(".json#", "_")}.npy', np.vstack([PP, r.x[:-1].reshape(n, 4)]))
