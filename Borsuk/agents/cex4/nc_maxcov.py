#!/usr/bin/env python3
"""cex4: MAXIMUM β-coverage of NC(β) by a compatible set of candidate units (exact MaxSAT among the candidates; units as in
nc_block.py).  Precomputes the full unit conflict graph (some pair of unit points > 1 apart), then RC2 maximises the number of
covered grid β.  Reports the optimum fraction (a barrier number for the candidate pool, evidence only).
Usage: nc_maxcov.py NCAND M NGRID SEED OUT"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, time, numpy as np
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF
NC_, MP_, NG, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
sys.argv = ['nc_block.py', str(NC_), str(MP_), str(NG), '0', str(SEED), (_paths_os.path.join(_paths_tmp(), 'nc_maxcov_dummy'))]
src = open('Borsuk/agents/cex4/nc_block.py').read().split('grid = list(')[0]
exec(src)
t0 = time.time(); betas = np.linspace(0, 2 * np.pi, NG, endpoint=False)
units = make_units(NC_); cov = np.array([blocked(D, betas) for (_, _, D) in units]); keep = cov.any(1)
units = [u for u, k in zip(units, keep) if k]; cov = cov[keep]; n = len(units)
pts = [np.vstack([u[0][None], u[1]]) for u in units]
conf = np.zeros((n, n), bool)
for i in range(n):
    for j in range(i + 1, n):
        if (d2(pts[i], pts[j]) > 1 + 1e-12).any(): conf[i, j] = conf[j, i] = True
w = WCNF(); top = n
for i in range(n):
    for j in range(i + 1, n):
        if conf[i, j]: w.append([-(i + 1), -(j + 1)])
for g in range(NG):
    top += 1; w.append([-top] + [int(i + 1) for i in np.flatnonzero(cov[:, g])])   # top -> some unit covers g
    w.append([top], weight=1)
with RC2(w) as rc:
    m = rc.compute(); cost = rc.cost
sel = [i for i in range(n) if m[i] > 0]
covered = cov[sel].any(0).mean() if sel else 0.0
res = dict(units=n, grid=NG, conflict_density=float(conf.mean()), max_single=float(cov.mean(1).max()), optimum_covered=float(covered), chosen=len(sel), cost=int(cost), sec=round(time.time() - t0, 1))
print(json.dumps(res)); json.dump(res, open(OUT + '.json', 'w'))
