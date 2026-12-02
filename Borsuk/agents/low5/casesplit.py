"""casesplit.py — X-dependent case split on deep lens caps (agent low5). NUMERICAL.
Deep caps D_ab = Omega5 ∩ {<x, u_ab> >= kappa_ab} (u_ab = lens direction -(p_a/|p_a| + p_b/|p_b|) normalised, kappa_ab = <L_ab, u_ab> - delta).
Validity: dist(D_ab, D_cd) > 1 for all 15 Petersen pairs => every admissible K meets the deep caps of an independent set of the
Petersen graph, contained in a maximal one I (5 stars, 10 triangles) => K lies in the reduced body Omega5^I (caps outside I removed).
Effectiveness: best power diagram of the contacts on each Omega5^I (all cells < 1)?  Usage: casesplit.py CONF.json delta[,delta..]"""
import numpy as np, sys, json, itertools
sys.path.insert(0, '.')
from fd import cells_diam2
from geom5 import power_cells
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']
Vp = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
cons = [{'type': 'ineq', 'fun': lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]}]
def support(u):
    best = None
    for s in range(4):
        res = minimize(lambda x: -u @ x, 0.1 * np.random.default_rng(s).normal(size=4), method='SLSQP', constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
        if best is None or -res.fun > -best.fun: best = res
    return best.x
U = np.array([-(Ph[a] + Ph[b]) for a, b in Vp]); U /= np.linalg.norm(U, axis=1, keepdims=True)
L = np.array([support(u) for u in U]); hL = np.einsum('ij,ij->i', L, U)
def mindist(i, j, kap):
    c2 = cons + [{'type': 'ineq', 'fun': lambda z: np.r_[z[:4] @ U[i] - kap[i], z[4:] @ U[j] - kap[j], r - z[4:] @ z[4:], 1 - ((z[4:] - P) ** 2).sum(1)]}]
    c2 = [{'type': 'ineq', 'fun': lambda z: np.r_[r - z[:4] @ z[:4], 1 - ((z[:4] - P) ** 2).sum(1), r - z[4:] @ z[4:], 1 - ((z[4:] - P) ** 2).sum(1), z[:4] @ U[i] - kap[i], z[4:] @ U[j] - kap[j]]}]
    res = minimize(lambda z: ((z[:4] - z[4:]) ** 2).sum(), np.r_[L[i], L[j]], method='SLSQP', constraints=c2, options={'ftol': 1e-14, 'maxiter': 500})
    return np.sqrt(res.fun) if res.success or True else np.nan
stars = [[k for k, v in enumerate(Vp) if i in v] for i in range(5)]
tris = [[Vp.index(tuple(sorted(p))) for p in itertools.combinations(t, 2)] for t in itertools.combinations(range(5), 3)]
MIS = stars + tris
def best_power_reduced(I, kap, fev=250):
    extra = [(U[k], kap[k]) for k in range(10) if k not in I]          # <x, u_k> <= kap_k
    def cellsI(w):
        Hs = power_cells(P, w); out = []
        for A, b in Hs:
            out.append((np.vstack([A] + [e[0][None] for e in extra]), np.r_[b, [e[1] for e in extra]]))
        return out
    def F(z):
        wd, _, _ = cells_diam2(P, r, cellsI(np.r_[0.0, z]), None, nstart=5, iters=15, seed=5)
        return float(np.where(wd < 0, 0, wd).max())
    best = None
    for z0 in [np.zeros(4), 0.03 * np.random.default_rng(1).normal(size=4)]:
        res = minimize(F, z0, method='Nelder-Mead', options={'maxfev': fev, 'initial_simplex': np.vstack([z0, z0 + 0.03 * np.eye(4)])})
        if best is None or res.fun < best.fun: best = res
    wd, _, _ = cells_diam2(P, r, cellsI(np.r_[0.0, best.x]), None, nstart=20, iters=30, seed=9)
    return float(np.where(wd < 0, 0, wd).max())
print('Petersen distances of lens points:', np.round([np.linalg.norm(L[i] - L[j]) for i, j in E], 3))
for delta in [float(t) for t in sys.argv[2].split(',')]:
    kap = hL - delta
    md = [mindist(i, j, kap) for i, j in E]
    print(json.dumps({'delta': delta, 'valid': bool(min(md) > 1), 'min_cap_distance': round(float(min(md)), 4)}), flush=True)
    if min(md) <= 1: continue
    vals = [round(best_power_reduced(I, kap), 4) for I in MIS]
    print(json.dumps({'delta': delta, 'case_values (5 stars, 10 triangles)': vals, 'max': max(vals)}), flush=True)
