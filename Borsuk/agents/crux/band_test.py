#!/usr/bin/env python3
"""band_test.py - 5-colourability of a point set with edges only for distances in [T, 1] (one-sided unit band; pairs > 1 allowed
in one class since a diameter-1 set never contains them).  Usage: band_test.py POINTS.npy T [TMAX]"""
import sys, numpy as np, time
from pysat.solvers import Cadical153
P = np.load(sys.argv[1]); T = float(sys.argv[2]); TMAX = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
n = len(P); D2 = np.sum((P[:, None] - P[None]) ** 2, 2)
iu = np.triu_indices(n, 1); d2 = D2[iu]
band = (d2 >= T * T - 1e-12) & (d2 <= TMAX * TMAX + 1e-12); far = d2 >= T * T - 1e-12
print('points', n, 'far edges (>= T)', int(far.sum()), 'band edges [T, TMAX]', int(band.sum()), 'edges > TMAX', int((d2 > TMAX * TMAX + 1e-12).sum()), flush=True)
for name, mask in (('band', band), ('far', far)):
    s = Cadical153(); var = lambda i, c: 5 * i + c + 1
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    I, J = iu[0][mask], iu[1][mask]
    for i, j in zip(I, J):
        for c in range(5): s.add_clause([-var(int(i), c), -var(int(j), c)])
    s.add_clause([var(0, 0)])
    t0 = time.time(); ok = s.solve(); print(name, 'SAT' if ok else 'UNSAT', round(time.time() - t0, 1), 's', flush=True)
    if ok and name == 'band':
        m = s.get_model(); col = np.array([next(c for c in range(5) if m[5 * i + c] > 0) for i in range(n)]); np.save(sys.argv[1].replace('.npy', '_bandcol_%g.npy' % T), col)
    s.delete()
