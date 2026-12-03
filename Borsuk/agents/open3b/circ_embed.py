r"""circ_embed.py - circular-embedding test (2D structure of Π) for residual configurations at r = 1/3.
A true realisation gives b-angles φ_i on S^1 with every patch edge at circular distance >= TH_X (different cells) or >= TH_S (same
cell).  MILP (HiGHS): exists φ with these separations?  Infeasible => the configuration is not realisable (given the thresholds).
Usage: circ_embed.py TH_X TH_S FILE.json [...]   (only relaxation-feasible candidates, t >= 0)"""
import sys, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
THX, THS = float(sys.argv[1]), float(sys.argv[2])
def embeddable(cells, E):
    n = len(cells); m = len(E)        # variables: φ_0..φ_{n-1}, y_0..y_{m-1}
    A = []; lo = []; hi = []
    for e, (i, j) in enumerate(E):
        th = THS if cells[i] == cells[j] else THX
        # w = φ_j - φ_i ; w + 360 y >= th ; w + 360 y <= 360 - th
        row = np.zeros(n + m); row[j] = 1; row[i] = -1; row[n + e] = 360
        A.append(row); lo.append(th); hi.append(360 - th)
    lb = np.r_[np.zeros(n), np.zeros(m)]; ub = np.r_[np.full(n, 360.0), np.ones(m)]; ub[0] = 0   # φ_0 = 0
    integ = np.r_[np.zeros(n), np.ones(m)]
    r = milp(c=np.zeros(n + m), constraints=LinearConstraint(np.array(A), lo, hi), integrality=integ, bounds=Bounds(lb, ub), options={'time_limit': 120})
    return r.status, (None if r.x is None else r.x[:n])
tot = emb = 0
for f in sys.argv[3:]:
    for k, c in enumerate(json.load(open(f))):
        if c['t'] is None or c['t'] < -1e-6: continue
        cells = [p[1] for p in c['points']]; E = [tuple(e) for e in c['edges']]
        st, x = embeddable(cells, E); tot += 1; emb += (st == 0)
        print(f'{f.split("/")[-1]} #{k}: {len(cells)} pts {len(E)} edges: ' + {0: 'EMBEDDABLE', 2: 'NOT embeddable (MILP infeasible)', 1: 'time limit'}.get(st, str(st)), flush=True)
print(f'thresholds {THX}/{THS}: candidates {tot}, circularly embeddable {emb}')
