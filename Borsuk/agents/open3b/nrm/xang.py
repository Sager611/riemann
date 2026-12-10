# xang.py SET.npy [EPSMAX_DEG] -- (approximately exact) normal margin for H' (SINGULAR.md s7):
# for every pair passing the sound superset test at EPSMAX, compute theta_ij = min angle(u, -w), u in L_X(y_i), w in L_X(y_j)
# by SLSQP (cells are spherically convex, inside 30-degree caps; 3 starts). margin = largest eps with {theta < eps} 5-colourable.
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, time, json, os
from scipy.optimize import minimize
from pysat.solvers import Cadical153
import xconf_lib as xl
r = float(os.environ.get('RR', 1/3)); R = np.sqrt(r)
X = np.load(sys.argv[1]); n = len(X); EM = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
out = os.environ.get('OUT', (_paths_os.path.join(_paths_tmp(), 'xang')))
t0 = time.time()
RM = [xl.rows_minus(X, X[i], r) for i in range(n)]
act = np.array([xl.ldp(*RM[i]) <= 1 + 1e-9 for i in range(n)])
def ldp_pt(A, b):
    from scipy.optimize import nnls
    E = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=50 * E.shape[1]); rr = E @ lam - f
    u = -rr[:4] / rr[4]; return u / np.linalg.norm(u)
P0 = [ldp_pt(*RM[i]) if act[i] else None for i in range(n)]
s = 2 * np.sin(np.radians(EM) / 2) + 1e-6
Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
I, J = np.nonzero(np.triu(Dm >= 2 - 2 * R - s - 1e-9, 1))
rows = []
SCR = os.environ.get('SCREEN', '0') == '1'
if SCR:
    rng = np.random.default_rng(11)
    def csamp(i, N=96):
        A, b = RM[i]; c = X[i] / np.linalg.norm(X[i]); out = []; tot = 0; tries = 0
        while tot < N and tries < 8:
            U = rng.normal(size=(40 * N, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
            U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, axis=1)]
            out.append(U); tot += len(U); tries += 1
        return np.vstack(out + [P0[i][None]])[:N + 1]
    SS = [csamp(i) if act[i] else None for i in range(n)]
for i, j in zip(I, J):
    if not (act[i] and act[j]): continue
    if SCR:
        a0 = np.degrees(np.arccos(np.clip((-(SS[i] @ SS[j].T)).max(), -1, 1)))
        if a0 > EM + 8: continue
    else:
        Am, bm = RM[i]; Ap, bp = xl.rows_plus(X, X[j], r, s)
        if xl.ldp(np.vstack([Am, Ap]), np.concatenate([bm, bp])) > 1 + 1e-9: continue
    A1, b1 = RM[i]; A2, b2 = RM[j]
    cons = [{'type': 'ineq', 'fun': lambda z: A1 @ z[:4] - b1, 'jac': lambda z: np.hstack([A1, np.zeros((len(A1), 4))])},
            {'type': 'ineq', 'fun': lambda z: A2 @ z[4:] - b2, 'jac': lambda z: np.hstack([np.zeros((len(A2), 4)), A2])},
            {'type': 'eq', 'fun': lambda z: np.array([z[:4] @ z[:4] - 1, z[4:] @ z[4:] - 1]),
             'jac': lambda z: np.array([np.r_[2 * z[:4], np.zeros(4)], np.r_[np.zeros(4), 2 * z[4:]]])}]
    f = lambda z: z[:4] @ z[4:]          # minimise <u, w>  (w in L(y_j); angle(u, -w) = arccos(-<u,w>))
    g = lambda z: np.r_[z[4:], z[:4]]
    best = np.inf
    for st in range(3):
        if st == 0: z0 = np.r_[P0[i], P0[j]]
        else:
            d = X[i] - X[j]; d /= np.linalg.norm(d)
            u0 = P0[i] + 0.5 * st * d; w0 = P0[j] - 0.5 * st * d
            z0 = np.r_[u0 / np.linalg.norm(u0), w0 / np.linalg.norm(w0)]
        o = minimize(f, z0, jac=g, constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-13})
        z = o.x; u = z[:4]; w = z[4:]
        if abs(u @ u - 1) < 1e-8 and abs(w @ w - 1) < 1e-8 and (A1 @ u - b1).min() > -1e-9 and (A2 @ w - b2).min() > -1e-9:
            best = min(best, np.degrees(np.arccos(np.clip(-(u @ w), -1, 1))))
    rows.append((int(i), int(j), float(best)))
rows = np.array(rows) if rows else np.zeros((0, 3))
np.save(out + '_ang.npy', rows)
tri = None
Cn = [i for i in range(n) if abs(X[i] @ X[i] - r) < 1e-9]
for a in Cn:
    for b_ in Cn:
        for c in Cn:
            if a < b_ < c and abs(Dm[a, b_] - 1) < 1e-9 and abs(Dm[a, c] - 1) < 1e-9 and abs(Dm[b_, c] - 1) < 1e-9 and np.linalg.norm(X[a] + X[b_] + X[c]) < 1e-9: tri = tri or (a, b_, c)
def sat(eps):
    S = Cadical153()
    for k in range(n):
        if act[k]: S.add_clause([5 * k + c + 1 for c in range(5)])
    for (i, j, a) in rows:
        if a < eps:
            for c in range(5): S.add_clause([-(5 * int(i) + c + 1), -(5 * int(j) + c + 1)])
    if tri:
        for k, v in enumerate(tri): S.add_clause([5 * v + k + 1])
    ok = S.solve(); S.delete(); return ok
lo, hi = 0.0, EM
if sat(hi): lo = hi
else:
    for _ in range(14):
        mid = (lo + hi) / 2
        if sat(mid): lo = mid
        else: hi = mid
nfin = int(np.isfinite(rows[:, 2]).sum()) if len(rows) else 0
print(json.dumps({'set': sys.argv[1], 'n': n, 'active': int(act.sum()), 'pairs_slsqp': len(rows), 'finite_angles': nfin,
                  'margin_deg': round(lo, 3), 'unsat_at': (round(hi, 3) if hi > lo else None), 'sec': round(time.time() - t0, 1)}), flush=True)
