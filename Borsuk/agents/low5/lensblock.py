"""lensblock.py — do the 10 lens points with the 15 Petersen pairs block every power diagram? (agent low5) NUMERICAL."""
import numpy as np, sys, json, itertools
sys.path.insert(0, '.')
from fd import diam_bodies
from scipy.optimize import minimize, milp, LinearConstraint, Bounds
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r)
Vp = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
def support(u):
    cons = [{'type': 'ineq', 'fun': lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]}]
    best = None
    for s in range(6):
        x0 = 0.1 * np.random.default_rng(s).normal(size=4)
        res = minimize(lambda x: -u @ x, x0, method='SLSQP', constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
        if best is None or -res.fun > -best.fun: best = res
    return best.x
L = np.array([support(-(Ph[a] + Ph[b])) for a, b in Vp])
D = np.sqrt(((L[:, None] - L[None]) ** 2).sum(2))
print('lens points: |L|^2', np.round((L ** 2).sum(1), 4))
print('dist to p_a, p_b:', [tuple(np.round(np.sqrt(((L[i] - P[list(Vp[i])]) ** 2).sum(1)), 4)) for i in range(10)])
print('Petersen distances:', np.round([D[i, j] for i, j in E], 4))
print('max non-Petersen distance:', np.round(max(D[i, j] for i in range(10) for j in range(i + 1, 10) if (i, j) not in E), 4))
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
    return -res.fun, np.r_[0, res.x[:4]], res.x[5:].reshape(n, 5).argmax(1)
t, w, asg = milp_t(list(L), E)
print('MILP over w with the 10 lens points and the 15 Petersen edges: t* =', round(t, 5), 'w =', np.round(w, 4), 'assignment', asg.tolist())
