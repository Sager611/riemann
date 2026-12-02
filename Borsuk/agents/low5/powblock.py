"""powblock.py — CEGAR search for a finite admissible K that blocks EVERY power diagram of its five contacts (agent low5).
K = contacts + unit pairs, all in Omega5, all distances <= 1. Weight vectors w (w_0 = 0, |w_j| <= W).
Step 1 (MILP, HiGHS): find w and a point-to-cell assignment with margin t > 0 such that no unit pair shares a cell.
Step 2: in the best cell of that w, find a far pair of Omega5 ∩ cell ∩ ⋂_{z in K} B(z, 1); add a unit sub-pair. Repeat.
Stops with BLOCKED (t* <= 0: no unblocked w in the box) or STUCK (w splits every compatible extension). NUMERICAL.
Usage: powblock.py CONF.json OUT.json [maxit=80] [seed=1]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import power_cells
from fd import cells_diam2
from scipy.optimize import milp, LinearConstraint, Bounds
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r)
OUT = sys.argv[2]; MAXIT = int(sys.argv[3]) if len(sys.argv) > 3 else 80; rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
W = 2 * R + 0.2; M = 2 * W + 2 * R + 2
K = [p.copy() for p in P]; U = []
def acoef(x):   # a[a][b] = |x - p_a|^2 - |x - p_b|^2 ; x in cell a iff w_a - w_b >= a[a][b] for all b
    s = ((x - P) ** 2).sum(1); return s[:, None] - s[None, :]
def solve_milp():
    n = len(K); nv = 4 + 1 + 5 * n            # w1..w4, t, u[x,a]
    iw = lambda a: None if a == 0 else a - 1
    rows, lo, hi = [], [], []
    for xi, x in enumerate(K):
        A = acoef(x)
        row = np.zeros(nv); row[5 + 5 * xi: 5 + 5 * xi + 5] = 1; rows.append(row); lo.append(1); hi.append(1)
        for a in range(5):
            for b in range(5):
                if a == b: continue
                row = np.zeros(nv)
                if iw(a) is not None: row[iw(a)] += 1
                if iw(b) is not None: row[iw(b)] -= 1
                row[4] = -1; row[5 + 5 * xi + a] = -M
                rows.append(row); lo.append(A[a, b] - M); hi.append(np.inf)
    for (i, j) in U:
        for a in range(5):
            row = np.zeros(nv); row[5 + 5 * i + a] = 1; row[5 + 5 * j + a] = 1; rows.append(row); lo.append(-np.inf); hi.append(1)
    c = np.zeros(nv); c[4] = -1
    integ = np.r_[np.zeros(5), np.ones(5 * n)]
    lb = np.r_[-W * np.ones(4), -1, np.zeros(5 * n)]; ub = np.r_[W * np.ones(4), 1, np.ones(5 * n)]
    res = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ, bounds=Bounds(lb, ub), options={'time_limit': 600, 'disp': False})
    if res.x is None: return None
    return -res.fun, np.r_[0.0, res.x[:4]]
t0 = time.time(); log = []
for it in range(MAXIT):
    sol = solve_milp()
    if sol is None: print('MILP failed'); break
    tstar, w = sol
    if tstar <= 1e-7:
        print(json.dumps({'it': it, 'status': 'BLOCKED', 'tstar': tstar, 'npts': len(K), 'npairs': len(U)})); break
    extra = [(z, 1.0) for z in K[5:]]
    wd, xp, xm = cells_diam2(P, r, power_cells(P, w), None, nstart=16, iters=30, seed=it + 7, extra_balls=extra if extra else None)
    a = int(np.argmax(wd)); D = wd[a]
    rec = {'it': it, 'tstar': round(float(tstar), 6), 'w': np.round(w, 5).tolist(), 'cell': a, 'D': round(float(D), 6), 'npts': len(K), 'sec': round(time.time() - t0, 1)}
    print(json.dumps(rec), flush=True); log.append(rec)
    if D <= 1 + 1e-6:
        print(json.dumps({'it': it, 'status': 'STUCK', 'w': w.tolist()})); break
    x, y = xp[a], xm[a]; m = (x + y) / 2; v = (y - x) / np.linalg.norm(y - x)
    # centre the unit sub-pair, then pull slightly towards the cell's interior (contact a direction)
    x1, y1 = m - v / 2, m + v / 2
    K.append(x1); K.append(y1); U.append((len(K) - 2, len(K) - 1))
Kd = np.array(K); D2 = ((Kd[:, None] - Kd[None]) ** 2).sum(2)
json.dump({'r': r, 'P': P.tolist(), 'K': Kd.tolist(), 'U': U, 'maxdist': float(np.sqrt(D2.max())), 'maxnorm2': float((Kd[5:] ** 2).sum(1).max()) if len(K) > 5 else 0, 'log': log}, open(OUT, 'w'))
print('final: points', len(K), 'pairs', len(U), 'max dist', np.sqrt(D2.max()), 'sec', round(time.time() - t0, 1))
