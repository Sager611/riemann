"""colour anatomy of exact adversaries: optimal colouring (min t SAT) vs nearest contact / lens region (numerical)."""
import numpy as np, sys, json, itertools
from fractions import Fraction as Fr
from pysat.solvers import Cadical153
def loadX(f):
    D = json.load(open(f)); P = np.array([[float(Fr(t)) for t in p] for p in D['contacts']])
    if 'SCALE' in D: Y = np.array(D['points'], float) / D['SCALE']
    else: Y = np.array([[float(Fr(t)) for t in p] for p in D['points']])
    return P, float(Fr(D['R'])), Y
def colour(X, t, fix=True):
    n = len(X); Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); I, J = np.nonzero(np.triu(Dm >= t, 1))
    s = Cadical153(); v = lambda i, c: int(5 * i + c + 1)
    for i in range(n): s.add_clause([v(i, c) for c in range(5)])
    for a, b in zip(I, J):
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    ok = s.solve(assumptions=[v(a, a) for a in range(5)]) if fix else s.solve()
    if not ok: return None, Dm
    m = s.get_model(); return np.array([next(c for c in range(5) if m[5 * i + c] > 0) for i in range(n)]), Dm
for f in sys.argv[1:]:
    P, r, Y = loadX(f); X = np.vstack([P, Y]); n = len(X)
    lo, hi = 0.80, 1.0
    for it in range(12):
        t = (lo + hi) / 2; col, Dm = colour(X, t)
        if col is None: lo = t
        else: hi = t; best = col
    col, Dm = colour(X, hi)
    Minv = np.linalg.inv(np.vstack([P.T, np.ones(5)])); mu = (Minv @ np.vstack([X.T, np.ones(n)])).T
    dP = np.sqrt(((X[:, None] - P[None]) ** 2).sum(2)); near = np.argmin(dP, 1)
    neg = [tuple(np.where(mu[i] < -1e-9)[0]) for i in range(n)]
    agree = np.mean(near[5:] == col[5:])
    print(f, 'n', n, 'r %.4f' % r, 'min t (contacts fixed 0..4) ~ %.4f' % hi, 'colour==nearest contact: %.2f' % agree)
    from collections import Counter
    byneg = {}
    for i in range(5, n):
        byneg.setdefault(neg[i], Counter())[int(col[i])] += 1
    for k in sorted(byneg, key=lambda k: (len(k), k)):
        if sum(byneg[k].values()) >= 3: print('   neg-coords', k, dict(byneg[k]))
