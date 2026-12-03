r"""v2_margin.py - V2 margin t_V2(X) = min over colourings c(x) in {Voronoi part, 3, 4} of the largest monochromatic distance (binary
search over the sorted distances with SAT).  Compare: free 5-colouring margin t*(X) (same search, all 5 colours allowed).
Usage: v2_margin.py [free] files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
FREE = sys.argv[1] == 'free'; files = sys.argv[2:] if FREE else sys.argv[1:]
def sat(n, vor, I, J, free):
    s = Cadical153(); v = lambda x, c: int(5 * x + c + 1)
    for x in range(n):
        allowed = range(5) if free else (int(vor[x]), 3, 4)
        s.add_clause([v(x, c) for c in allowed])
        for c in range(5):
            if c not in allowed: s.add_clause([-v(x, c)])
    for x, y in zip(I, J):
        for c in range(5): s.add_clause([-v(x, c), -v(y, c)])
    if free:
        for k in range(3): s.add_clause([v(k, k)])
    ok = s.solve(); s.delete(); return ok
for f in files:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci != [0, 1, 2]: X = np.vstack([X[ci], np.delete(X, ci, 0)]); ci = [0, 1, 2]
    Pc, Wb, Pb = xlib.frame(X, ci)
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[:3] = [0, 1, 2]
    if n > 2500: print(f.split('/')[-1], 'too large, skipped'); continue
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); iu = np.triu_indices(n, 1); d = D[iu]
    cand = np.unique(d[d > 0.7]); lo, hi = 0, len(cand) - 1        # find the smallest T in cand with SAT for edges d >= T ... monotone
    def ok_at(t):
        m = d >= t; return sat(n, vor, iu[0][m], iu[1][m], FREE)
    if not ok_at(cand[hi] if len(cand) else 1.0): print(f.split('/')[-1], 'not colourable even at the max distance'); continue
    while lo < hi:
        mid = (lo + hi) // 2
        if ok_at(cand[mid]): hi = mid
        else: lo = mid + 1
    # colouring exists for edges d >= cand[lo]: then the max monochromatic distance is the largest distance < cand[lo]
    below = d[d < cand[lo]]
    print(f'{f.split("/")[-1]:36s} n {n:5d}: {"free 5-col" if FREE else "V2"} margin {below.max() if len(below) else 0:.5f}', flush=True)
