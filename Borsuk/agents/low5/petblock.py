"""petblock.py — realise the Petersen graph on 10 points near the lens points with exact unit Petersen distances, all other distances
<= 1, inside Omega5; then test (MILP) whether every power diagram of the contacts puts a Petersen pair in one cell (agent low5).
NUMERICAL search; exact certification by petcert.py.  Usage: petblock.py CONF.json OUT.json [seed]"""
import numpy as np, sys, json, itertools
sys.path.insert(0, '.')
from scipy.optimize import minimize, milp, LinearConstraint, Bounds
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r); OUT = sys.argv[2]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
Vp = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
NE = [(i, j) for i in range(10) for j in range(i + 1, 10) if (i, j) not in E]
Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
def support(u):
    cons = [{'type': 'ineq', 'fun': lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]}]
    best = None
    for s in range(6):
        res = minimize(lambda x: -u @ x, 0.1 * np.random.default_rng(s).normal(size=4), method='SLSQP', constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
        if best is None or -res.fun > -best.fun: best = res
    return best.x
L = np.array([support(-(Ph[a] + Ph[b])) for a, b in Vp])
W = 2 * R + 0.2; M = 2 * W + 2 * R + 2
def milp_t(K, U):
    n = len(K); nv = 5 + 5 * n; rows, lo, hi = [], [], []
    for xi, x in enumerate(K):
        s = ((x - P) ** 2).sum(1); A = s[:, None] - s[None, :]
        row = np.zeros(nv); row[5 + 5 * xi: 10 + 5 * xi] = 1; rows.append(row); lo.append(1); hi.append(1)
        for a in range(5):
            for b in range(5):
                if a == b: continue
                row = np.zeros(nv)
                if a: row[a - 1] += 1
                if b: row[b - 1] -= 1
                row[4] = -1; row[5 + 5 * xi + a] = -M; rows.append(row); lo.append(A[a, b] - M); hi.append(np.inf)
    for (i, j) in U:
        for a in range(5):
            row = np.zeros(nv); row[5 + 5 * i + a] = 1; row[5 + 5 * j + a] = 1; rows.append(row); lo.append(-np.inf); hi.append(1)
    c = np.zeros(nv); c[4] = -1
    res = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.r_[np.zeros(5), np.ones(5 * n)],
               bounds=Bounds(np.r_[-W * np.ones(4), -1, np.zeros(5 * n)], np.r_[W * np.ones(4), 1, np.ones(5 * n)]))
    return -res.fun, np.r_[0, res.x[:4]]
TAU = 1e-6
def cons_in(z):
    Z = z.reshape(10, 4)
    out = [r - TAU - (Z ** 2).sum(1)]
    out.append((1 - ((Z[:, None, :] - P[None]) ** 2).sum(2)).ravel())
    out.append(np.array([1 - TAU - ((Z[i] - Z[j]) ** 2).sum() for i, j in NE]))
    return np.concatenate(out)
def cons_eq(z):
    Z = z.reshape(10, 4); return np.array([((Z[i] - Z[j]) ** 2).sum() - 1 for i, j in E])
rng = np.random.default_rng(seed)
z0 = (L + 0.003 * rng.normal(size=L.shape)).ravel() if seed else L.ravel()
res = minimize(lambda z: ((z - L.ravel()) ** 2).sum(), z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons_in}, {'type': 'eq', 'fun': cons_eq}], options={'maxiter': 2000, 'ftol': 1e-15})
Z = res.x.reshape(10, 4)
feas = cons_in(res.x).min(); eq = np.abs(cons_eq(res.x)).max()
print('realisation: success', res.success, 'min ineq', feas, 'max |eq|', eq, 'max move', np.abs(Z - L).max())
K = list(P) + list(Z); U = [(5 + i, 5 + j) for i, j in E]
# unit pairs contact-lens (distance 1 within 1e-9) also count
for i, (a, b) in enumerate(Vp):
    for c in (a, b):
        if abs(((Z[i] - P[c]) ** 2).sum() - 1) < 1e-9: U.append((c, 5 + i))
t, w = milp_t(K, U)
print('MILP: t* =', round(t, 6), ' (t* < 0: no weight vector splits K)  unit pairs used:', len(U))
json.dump({'r': r, 'P': P.tolist(), 'Z': Z.tolist(), 'E': E, 'U': U, 'tstar': t, 'feas': float(feas), 'eq': float(eq)}, open(OUT, 'w'))
