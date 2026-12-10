#!/usr/bin/env python3
"""fansat.py (agent crux3): can an admissible crux4 set defeat EVERY central simplex fan at threshold t (i.e. CF0₄ margin < 1 − t)?
CEGAR over rotations with SAT: pool = given point sets (all within Ω) + random near-sphere points of Ω; X ⊂ pool must contain the
contacts, have all distances ≤ 1 (binary clauses), and for every sampled rotation contain a pair at distance ≥ t in one cell (pair
variables y_ij ⇒ x_i ∧ x_j; one clause per rotation).  SAT ⇒ candidate X; its best fan value t_CF(X) (20,000 Haar + Nelder–Mead); if
t_CF(X) < t the best rotations for X are added to the sample; UNSAT ⇒ no subset of this pool defeats the sample.  Numerical.
Usage: fansat.py BODY.json t NROT0 ITERS NRAND SEED SET1 [SET2 ...]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
from pysat.solvers import Cadical195
B = json.load(open(sys.argv[1])); t = float(sys.argv[2]); NR0, ITERS, NRAND, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed); P = np.array(B['P'], float); r = float(np.mean((P ** 2).sum(1)))
pts = [P]
for fn in sys.argv[7:]:
    if fn.endswith('.npy'): Y = np.load(fn)[:, :4]
    else:
        JJ = json.load(open(fn)); dn = Fr(JJ['Dn']) if 'Dn' in JJ else Fr(1)      # cert4.py stores integer numerators over Dn
        Y = np.array([[float(Fr(c) / dn) for c in p] for p in JJ['points']])
    pts.append(Y[4:] if np.allclose(Y[:4], P, atol=1e-6) else Y)
D = rng.normal(size=(NRAND * 30, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); Z = D * np.sqrt(r) * rng.uniform(0.9, 1.0, (len(D), 1)) ** 0.25
ok = (Z * Z).sum(1) < r
for q in P: ok &= ((Z - q) ** 2).sum(1) <= 1
pts.append(Z[ok][:NRAND]); X = np.vstack(pts)
keep = np.ones(len(X), bool)                        # drop points outside Omega and near-duplicates
keep &= (X * X).sum(1) <= r * (1 + 1e-9)
for q in P: keep &= ((X - q) ** 2).sum(1) <= 1 + 1e-9
X = X[keep]; M = len(X)
D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = np.argwhere(np.triu((D2 >= t * t) & (D2 <= 1 + 1e-9), 1)); inc = np.argwhere(np.triu(D2 > 1 + 1e-9, 1))
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    Mx = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(Mx); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
iu = np.triu_indices(4, 1)
def mval(Y, V):
    E = ((Y[:, None] - Y[None]) ** 2).sum(-1); cl = np.argmax(Y @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((E * same).max()))
def best_rots(Y, nh=20000, top=int(__import__('os').environ.get('TOPROT', '30'))):
    Hs = haar(nh); E = ((Y[:, None] - Y[None]) ** 2).sum(-1); vals = np.empty(nh)
    CL = np.argmax(np.einsum('pd,nkd->pnk', Y, np.einsum('kd,ned->nke', V5, Hs)), 2)
    for i in range(nh): same = CL[:, i][:, None] == CL[:, i][None]; vals[i] = (E * same).max()
    out = []
    for i0 in np.argsort(vals)[:top]:
        def f(w, h0=Hs[i0]):
            A = np.zeros((4, 4)); A[iu] = w; return mval(Y, V5 @ (expm(A - A.T) @ h0).T)
        res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 500, 'xatol': 1e-6, 'fatol': 1e-7})
        A = np.zeros((4, 4)); A[iu] = res.x; out.append((float(res.fun), expm(A - A.T) @ Hs[i0]))
    out.sort(key=lambda z: z[0]); return out
x = lambda i: int(i) + 1; y = lambda p: int(M + 1 + p)
base_clauses = [[-x(i), -x(j)] for i, j in inc] + [[x(i)] for i in range(4)]
for p, (i, j) in enumerate(far): base_clauses += [[-y(p), x(i)], [-y(p), x(j)]]
rots = list(haar(NR0)); log = {'pool': M, 'far_pairs': len(far), 'incompatible_pairs': len(inc), 't': t, 'iters': []}
print(json.dumps({k: log[k] for k in ('pool', 'far_pairs', 'incompatible_pairs', 't')}), flush=True)
S = Cadical195()                                   # incremental: rotation clauses are only ever added
for c in base_clauses: S.add_clause([int(l) for l in c])
def add_rot(h):
    cl = np.argmax(X @ (V5 @ h.T).T, 1); same = cl[far[:, 0]] == cl[far[:, 1]]; idx = np.flatnonzero(same)
    S.add_clause([int(y(int(p))) for p in idx] if len(idx) else [-x(0)])
for h in rots: add_rot(h)
for it in range(ITERS):
    sat = S.solve(); rec = {'it': it, 'rotations': len(rots), 'SAT': bool(sat)}
    if not sat: rec['verdict'] = 'UNSAT: no subset of the pool defeats the sampled rotations at t'; log['iters'].append(rec); print(json.dumps(rec), flush=True); break
    mdl = S.get_model(); chosen = [i for i in range(M) if mdl[i] > 0]; Y = X[chosen]
    br = best_rots(Y); rec['n_X'] = len(chosen); rec['t_CF_X'] = round(br[0][0], 4)
    if br[0][0] >= t: rec['verdict'] = 'FOUND: an admissible set defeating every fan found at t (CF0₄ margin < 1 − t)'; log['iters'].append(rec); print(json.dumps(rec), flush=True)
    np.save((_paths_os.path.join(_paths_tmp(), 'crux3_fansat_X_%s_%d.npy')) % (t, seed), Y)
    if br[0][0] >= t: break
    new = [h for v, h in br if v < t]; rots += new
    for h in new: add_rot(h)
    log['iters'].append(rec); print(json.dumps(rec), flush=True)
json.dump(log, open((_paths_os.path.join(_paths_tmp(), 'crux3_fansat_%s_%d.json')) % (t, seed), 'w'))
