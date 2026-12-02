"""colanat.py — anatomy of an optimal 5-colouring (far graph at t) of a finite five-contact set (agent low5). NUMERICAL."""
import numpy as np, sys, json, itertools
from pysat.solvers import Cadical153
sys.path.insert(0, '.')
X = np.load(sys.argv[1]); J = json.load(open(sys.argv[2])); P = np.array(J['P']); t = float(sys.argv[3]); n = len(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); I, Jj = np.nonzero(np.triu(D >= t, 1))
s = Cadical153(); v = lambda i, c: int(5 * i + c + 1)
for i in range(n): s.add_clause([v(i, c) for c in range(5)])
for a, b in zip(I, Jj):
    for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
# contacts are the first five points: fix their colours to 0..4 if possible (symmetry breaking); fall back if UNSAT
fixed = s.solve(assumptions=[v(a, a) for a in range(5)])
if not fixed: s.solve()
model = s.get_model(); col = np.array([next(c for c in range(5) if model[5 * i + c] > 0) for i in range(n)])
print('t', t, 'colourable with contacts on distinct colours:', fixed)
Minv = np.linalg.inv(np.vstack([P.T, np.ones(5)]))
mu = (Minv @ np.vstack([X.T, np.ones(n)])).T
near = np.argmin(((X[:, None] - P[None]) ** 2).sum(2), 1)
far2 = np.argsort(-((X[:, None] - P[None]) ** 2).sum(2), 1)[:, :2]
for c in range(5):
    S = np.where(col == c)[0]
    if len(S) == 0: continue
    agree = np.mean(near[S] == c) if fixed else float('nan')
    lens = {}
    for i in S:
        if (mu[i] < 0).sum() >= 2: k = tuple(sorted(np.where(mu[i] < 0)[0][:2])); lens[k] = lens.get(k, 0) + 1
    print(f"class {c}: {len(S)} pts, diam {D[np.ix_(S, S)].max():.4f}, share with nearest contact = class: {agree:.2f}, |x| mean {np.linalg.norm(X[S], axis=1).mean():.3f}, two-negative-coordinate (lens) regions: {dict(sorted(lens.items(), key=lambda kv: -kv[1])[:6])}")
