"""sepval2.py (agent t4dep): values (smallest threshold t at which a colouring exists, by bisection over the pair distances) of COL
(unrestricted 5-colouring), SEP-1 (contacts p_a -> a) and SEP-1c (contacts -> their cluster colours, delta = 1/2) on point sets given
as .npy (contacts first, 4-D).  A colouring at threshold t means no monochromatic pair at distance >= t.  Usage: sepval2.py SET.npy ..."""
import sys, json
import numpy as np
from pysat.solvers import Cadical153
for f in sys.argv[1:]:
    X = np.load(f)[:, :4]; n = len(X); P = X[:5]
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); I, J = np.nonzero(np.triu(D >= 0.5, 1)); d = D[I, J]; o = np.argsort(-d); I, J, d = I[o], J[o], d[o]
    cl = list(range(5))
    for _ in range(5):
        for a in range(5):
            for b in range(5):
                if D[a, b] < 0.5: cl[a] = cl[b] = min(cl[a], cl[b])
    CLU = sorted(set(cl)); pre_c = {a: CLU.index(cl[a]) for a in range(5)}
    def ok(k, pre):
        s = Cadical153(); v = lambda i, c: 5 * i + c + 1
        for i in range(n): s.add_clause([v(i, c) for c in range(5)])
        for i, c in pre.items(): s.add_clause([v(i, c)])
        for a, b in zip(I[:k], J[:k]):
            for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
        res = s.solve(); s.delete(); return res
    def value(pre):
        lo, hi = 0, len(d)
        if ok(hi, pre): return 0.5
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ok(mid, pre): lo = mid
            else: hi = mid
        return float(d[lo])          # colouring exists exactly when the pairs at distance >= d[lo]... (largest blocked pair distance)
    print(json.dumps({'set': f.split('/')[-1], 'n': n, 'clusters': [[a for a in range(5) if cl[a] == c] for c in CLU],
                      'COL': round(value({}), 6), 'SEP1': round(value({a: a for a in range(5)}), 6), 'SEP1c': round(value(pre_c), 6)}), flush=True)
