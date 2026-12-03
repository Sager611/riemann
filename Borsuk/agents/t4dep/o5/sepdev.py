"""sepdev.py (agent t4dep): how far are SEP-1 colourings from the contacts' Voronoi colouring?  For a set K: the Voronoi colouring's
monochromatic near-diametral pairs (conflicts), and a SEP-1 colouring minimising the number of points NOT coloured by their nearest contact
(MaxSAT-style: SAT with a cardinality bound, bisection).  Reports the minimal deviation and how close deviators are to Voronoi walls.
Usage: sepdev.py T NAME [NAME ...]"""
import sys, os, json
import numpy as np
from pysat.solvers import Cadical153
from pysat.card import ITotalizer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1])
for B in blockers.load_all():
    if B['name'] not in sys.argv[2:]: continue
    X = B['Xf']; n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    near = np.argmin(D[:, :5], 1); near[:5] = np.arange(5)
    L = [[u] if u < 5 else [a for a in range(5) if not far[u, a]] for u in range(n)]
    I, J = np.nonzero(np.triu(far, 1)); vconf = sum(1 for a, b in zip(I, J) if near[a] == near[b])
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1; dev = [n * 5 + 1 + i for i in range(n)]
    for i in range(n):
        s.add_clause([v(i, c) for c in L[i]])
        for c in range(5):
            if c not in L[i]: s.add_clause([-v(i, c)])
        s.add_clause([v(i, int(near[i])), dev[i]])             # dev_i true if i not coloured by its nearest contact
    for a, b in zip(I, J):
        for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
    tot = ITotalizer(lits=dev[5:], ubound=n, top_id=n * 6 + 1)
    for cl in tot.cnf.clauses: s.add_clause(cl)
    def solve(k):
        ok = s.solve(assumptions=[-tot.rhs[k]] if k < len(tot.rhs) else []); m = s.get_model() if ok else None
        return None if not ok else [next(c for c in range(5) if m[5 * i + c] > 0) for i in range(n)]
    lo, hi = -1, n
    best = solve(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2; c = solve(mid)
        if c is not None: hi, best = mid, c
        else: lo = mid
    devs = [i for i in range(5, n) if best[i] != near[i]]
    wall = [sorted(D[i, :5])[1] - sorted(D[i, :5])[0] for i in devs]; wall_all = [sorted(D[i, :5])[1] - sorted(D[i, :5])[0] for i in range(5, n)]
    print(json.dumps({'set': B['name'], 'n': n, 'T': T, 'voronoi_conflicts': vconf, 'min_deviating_points': hi,
                      'median_wall_gap_deviators': round(float(np.median(wall)), 4) if wall else None, 'median_wall_gap_all': round(float(np.median(wall_all)), 4)}))
