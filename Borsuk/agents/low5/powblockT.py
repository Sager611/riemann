"""powblockT.py — level-T CEGAR: find an admissible K (diam <= 1, contacts + points of Omega5) such that EVERY power diagram of the
contacts has a part containing two points of K at distance >= T (agent low5). T < 1 tests whether K-dependent power diagrams can
give a uniform margin. NUMERICAL. Usage: powblockT.py CONF.json T OUT.json [maxit=60]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import power_cells
from fd import cells_diam2
from scipy.optimize import milp, LinearConstraint, Bounds
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r)
T = float(sys.argv[2]); OUT = sys.argv[3]; MAXIT = int(sys.argv[4]) if len(sys.argv) > 4 else 60
TAU = 1e-6; W = 2 * R + 0.2; M = 2 * W + 2 * R + 2
K = [p.copy() for p in P]
def far_pairs():
    X = np.array(K); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
    return [(i, j) for i in range(len(K)) for j in range(i + 1, len(K)) if D[i, j] >= T - 1e-12]
def solve_milp(U):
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
               bounds=Bounds(np.r_[-W * np.ones(4), -1, np.zeros(5 * n)], np.r_[W * np.ones(4), 1, np.ones(5 * n)]), options={'time_limit': 900})
    if res.x is None: return None
    return -res.fun, np.r_[0.0, res.x[:4]]
t0 = time.time(); status = 'MAXIT'; log = []
for it in range(MAXIT):
    U = far_pairs(); sol = solve_milp(U)
    if sol is None: status = 'MILPFAIL'; break
    tstar, w = sol
    rec = {'it': it, 'tstar': round(float(tstar), 6), 'npts': len(K), 'nfar': len(U), 'sec': round(time.time() - t0, 1), 'added': []}
    if tstar <= 1e-7: status = 'BLOCKED'; print(json.dumps(rec), flush=True); break
    added = 0
    for a in np.random.default_rng(it).permutation(5):
        extra = [(z, (1 - TAU) ** 2) for z in K[5:]]
        wd, xp, xm = cells_diam2(P, r - TAU, power_cells(P, w), None, nstart=12, iters=30, seed=it * 5 + int(a) + 1, extra_balls=extra if extra else None)
        if wd[a] < T + 1e-6: continue
        x, y = xp[a], xm[a]; D = wd[a]; v = (y - x) / D; m = (x + y) / 2
        L = min(D, 1 - 2 * TAU) if D > T + 2e-6 else D           # keep the pair inside [T, 1)
        L = max(L, T + 1e-6)
        K.append(m - v * L / 2); K.append(m + v * L / 2); added += 1
        rec['added'].append([int(a), round(float(D), 5)])
        break
    print(json.dumps(rec), flush=True); log.append(rec)
    if added == 0: status = 'STUCK'; break
X = np.array(K); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
print(json.dumps({'status': status, 'T': T, 'points': len(K), 'maxdist': float(D.max()), 'sec': round(time.time() - t0, 1)}))
json.dump({'status': status, 'T': T, 'r': r, 'P': P.tolist(), 'K': X.tolist(), 'log': log}, open(OUT, 'w'))
