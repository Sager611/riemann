"""powblock2.py — CEGAR for a finite admissible K blocking EVERY power diagram of its five contacts (agent low5). NUMERICAL search;
exact certification separately (powcert.py). Differences to powblock.py: per MILP solution w, up to 5 new unit pairs (one per cell
with a compatible far pair), each re-optimised to maximise its power-score margin inside the cell (robust blocking), with slack TAU
in all non-unit constraints (room for exact rationalisation).  Usage: powblock2.py CONF.json OUT.json [maxit=60] [seed=1]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import power_cells
from fd import cells_diam2
from scipy.optimize import milp, LinearConstraint, Bounds, minimize
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r)
OUT = sys.argv[2]; MAXIT = int(sys.argv[3]) if len(sys.argv) > 3 else 60; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
TAU = 1e-6; W = 2 * R + 0.2; M = 2 * W + 2 * R + 2
K = [p.copy() for p in P]; U = []
def scores(x, w): return ((x - P) ** 2).sum(1) - w
def solve_milp():
    n = len(K); nv = 5 + 5 * n
    rows, lo, hi = [], [], []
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
               bounds=Bounds(np.r_[-W * np.ones(4), -1, np.zeros(5 * n)], np.r_[W * np.ones(4), 1, np.ones(5 * n)]), options={'time_limit': 1800})
    if res.x is None: return None
    return -res.fun, np.r_[0.0, res.x[:4]]
def robust_pair(x0, y0, a, w):
    Z = np.array(K)
    def cons(u):
        x, y = u[:4], u[4:8]; t = u[8]
        out = [r - TAU - x @ x, r - TAU - y @ y]
        out += list((1 - TAU) - ((x - Z) ** 2).sum(1)) + list((1 - TAU) - ((y - Z) ** 2).sum(1))
        sx = scores(x, w); sy = scores(y, w)
        out += [sx[b] - sx[a] - t for b in range(5) if b != a] + [sy[b] - sy[a] - t for b in range(5) if b != a]
        return np.array(out)
    eq = lambda u: np.array([((u[:4] - u[4:8]) ** 2).sum() - 1.0])
    u0 = np.r_[x0, y0, 0.0]
    res = minimize(lambda u: -u[8], u0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}, {'type': 'eq', 'fun': eq}], options={'maxiter': 400, 'ftol': 1e-12})
    u = res.x
    if cons(u).min() < -1e-12 or abs(eq(u)[0]) > 1e-10 or u[8] <= 0: return None
    return u[:4], u[4:8], u[8]
t0 = time.time(); log = []; status = 'MAXIT'
for it in range(MAXIT):
    sol = solve_milp()
    if sol is None: status = 'MILPFAIL'; break
    tstar, w = sol
    rec = {'it': it, 'tstar': round(float(tstar), 6), 'w': np.round(w, 5).tolist(), 'npts': len(K), 'sec': round(time.time() - t0, 1), 'added': []}
    if tstar <= 1e-7:
        status = 'BLOCKED'; print(json.dumps(rec), flush=True); log.append(rec); break
    added = 0
    for a in range(5):
        extra = [(z, (1 - TAU) ** 2) for z in K[5:]]
        wd, xp, xm = cells_diam2(P, r - TAU, power_cells(P, w), None, nstart=12, iters=30, seed=it * 5 + a + seed, extra_balls=extra if extra else None)
        if wd[a] <= 1 + 1e-6: continue
        x, y = xp[a], xm[a]; m = (x + y) / 2; v = (y - x) / np.linalg.norm(y - x)
        rp = robust_pair(m - v / 2, m + v / 2, a, w)
        if rp is None: continue
        K.append(rp[0]); K.append(rp[1]); U.append((len(K) - 2, len(K) - 1)); added += 1
        rec['added'].append([a, round(float(wd[a]), 5), round(float(rp[2]), 5)])
    print(json.dumps(rec), flush=True); log.append(rec)
    if added == 0: status = 'STUCK'; break
Kd = np.array(K); D2 = ((Kd[:, None] - Kd[None]) ** 2).sum(2)
json.dump({'status': status, 'r': r, 'P': P.tolist(), 'K': Kd.tolist(), 'U': U, 'maxdist': float(np.sqrt(D2.max())), 'log': log}, open(OUT, 'w'))
print(json.dumps({'status': status, 'points': len(K), 'pairs': len(U), 'maxdist': float(np.sqrt(D2.max())), 'sec': round(time.time() - t0, 1)}))
