"""petsym.py — Petersen blocking sets at the regular five-contact configuration (agent low5). NUMERICAL exploration.
z_jk = s R d_jk (d_jk = -(u_j + u_k)/|u_j + u_k|), s = sqrt(3/(10 r)) gives exact unit Petersen distances; perturb by EPS, restore
the 15 unit distances (SLSQP projection), check admissibility, and test with the MILP whether every weight vector leaves a
Petersen pair in one cell (t* < 0 also covers every tie-breaking).  Usage: petsym.py r EPS ntrials seed"""
import numpy as np, sys, json, itertools
sys.path.insert(0, '.')
from geom5 import simplex_dirs
from scipy.optimize import minimize, milp, LinearConstraint, Bounds
r = float(sys.argv[1]); EPS = float(sys.argv[2]); NT = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
R = np.sqrt(r); U = simplex_dirs(); P = R * U
Vp = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
NE = [(i, j) for i in range(10) for j in range(i + 1, 10) if (i, j) not in E]
D = np.array([-(U[j] + U[k]) / np.linalg.norm(U[j] + U[k]) for j, k in Vp])
s = np.sqrt(3 / (10 * r)); Z0 = s * R * D
W = 2 * R + 0.2; M = 2 * W + 2 * R + 2
def milp_t(K, Up):
    n = len(K); nv = 5 + 5 * n; rows, lo, hi = [], [], []
    for xi, x in enumerate(K):
        sc = ((x - P) ** 2).sum(1); A = sc[:, None] - sc[None, :]
        row = np.zeros(nv); row[5 + 5 * xi: 10 + 5 * xi] = 1; rows.append(row); lo.append(1); hi.append(1)
        for a in range(5):
            for b in range(5):
                if a == b: continue
                row = np.zeros(nv)
                if a: row[a - 1] += 1
                if b: row[b - 1] -= 1
                row[4] = -1; row[5 + 5 * xi + a] = -M; rows.append(row); lo.append(A[a, b] - M); hi.append(np.inf)
    for (i, j) in Up:
        for a in range(5):
            row = np.zeros(nv); row[5 + 5 * i + a] = 1; row[5 + 5 * j + a] = 1; rows.append(row); lo.append(-np.inf); hi.append(1)
    c = np.zeros(nv); c[4] = -1
    res = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.r_[np.zeros(5), np.ones(5 * n)],
               bounds=Bounds(np.r_[-W * np.ones(4), -1, np.zeros(5 * n)], np.r_[W * np.ones(4), 1, np.ones(5 * n)]))
    return -res.fun, np.r_[0, res.x[:4]]
def admissible(Z, tol=1e-9):
    a = (Z ** 2).sum(1).max() < r - tol
    b = ((Z[:, None, :] - P[None]) ** 2).sum(2).max() <= 1 + tol
    c = max(((Z[i] - Z[j]) ** 2).sum() for i, j in NE) <= 1 + tol
    e = max(abs(((Z[i] - Z[j]) ** 2).sum() - 1) for i, j in E)
    return a and b and c, e
print('symmetric: admissible', admissible(Z0), ' max |z - p|^2', round(((Z0[:, None] - P[None]) ** 2).sum(2).max(), 5))
t, w = milp_t(list(P) + list(Z0), [(5 + i, 5 + j) for i, j in E]); print('symmetric t* =', round(t, 6), 'w', np.round(w, 4))
res_all = []
for trial in range(NT):
    Zt = Z0 + EPS * rng.normal(size=Z0.shape)
    def cin(z):
        Zz = z.reshape(10, 4)
        return np.r_[r - 1e-6 - (Zz ** 2).sum(1), (1 - ((Zz[:, None, :] - P[None]) ** 2).sum(2)).ravel(), [1 - 1e-6 - ((Zz[i] - Zz[j]) ** 2).sum() for i, j in NE]]
    ceq = lambda z: np.array([((z.reshape(10, 4)[i] - z.reshape(10, 4)[j]) ** 2).sum() - 1 for i, j in E])
    res = minimize(lambda z: ((z - Zt.ravel()) ** 2).sum(), Zt.ravel(), method='SLSQP', constraints=[{'type': 'ineq', 'fun': cin}, {'type': 'eq', 'fun': ceq}], options={'maxiter': 1000, 'ftol': 1e-16})
    Z = res.x.reshape(10, 4); adm, e = admissible(Z)
    if not adm or e > 1e-9: res_all.append(None); print('trial', trial, 'projection failed', adm, e); continue
    t, w = milp_t(list(P) + list(Z), [(5 + i, 5 + j) for i, j in E])
    res_all.append(t); print('trial', trial, 't* =', round(t, 6), ' move', round(np.abs(Z - Z0).max(), 4), flush=True)
    if t < -1e-6: json.dump({'r': r, 'P': P.tolist(), 'Z': Z.tolist(), 'E': E, 'tstar': t}, open(f'tmp/petsym_{r}_{trial}.json', 'w'))
