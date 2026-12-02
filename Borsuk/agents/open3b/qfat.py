"""qfat.py - quarter rules with macroscopic fat contacts (open3b).
Classes 0..3 = b-quarters (rotation alpha), 4 = extra.  Contacts get distinct classes kappa (all 5*4*3 assignments);
points within distance rho of contact v are FIXED to kappa(v); other non-contact points with |b| >= h are FIXED to their quarter;
remaining points free (SAT).  Report for each (rho, h, T) whether some (alpha, kappa) works."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from pysat.solvers import Cadical153
def works(X, T, rho, h, alphas):
    n = len(X); D2 = c3b.dist2(X); E = np.argwhere(np.triu(D2 >= T * T - 1e-12, 1))
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); ang = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    dc = np.sqrt(c3b.dist2(X, c3b.P)); near = np.argmin(dc, 1); isfat = (np.min(dc, 1) <= rho)
    for al in alphas:
        q = (((ang - al) % 360) // 90).astype(int)
        for kap in itertools.permutations(range(5), 3):
            fix = {k: kap[k] for k in range(3)}; bad = False
            for i in range(3, n):
                if isfat[i]: fix[i] = kap[near[i]]
                elif nb[i] >= h: fix[i] = int(q[i])
            # quick check of fixed-fixed conflicts
            for i, j in E:
                if i in fix and j in fix and fix[i] == fix[j]: bad = True; break
            if bad: continue
            col = c3b.sat_colour(n, E, 5, fix=fix)
            if col is not None: return True, al, kap
    return False, None, None
for f in sys.argv[1:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    for T in [0.95, 0.97]:
        for rho in [0.2, 0.3, 0.4, 0.5]:
            h = 0.1
            ok, al, kap = works(X, T, rho, h, np.arange(0, 90, 3.0))
            print(f'{f.split("/")[-1]} T={T} rho={rho} h={h}: {"WORKS alpha=%s kappa=%s" % (al, kap) if ok else "FAILS for all alpha, kappa"}', flush=True)

