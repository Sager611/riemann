"""tfar.py — far-graph 5-colourability of a finite set at thresholds t (agent low5). t(X) < t iff the graph {|x - y| >= t} is
5-colourable. NUMERICAL (floats; exactification separately). Usage: tfar.py X.npy t1,t2,..."""
import numpy as np, sys
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); n = len(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
print('n', n, 'diam', D.max())
for t in [float(s) for s in sys.argv[2].split(',')]:
    I, J = np.nonzero(np.triu(D >= t, 1))
    s = Cadical153(); v = lambda i, c: int(5 * i + c + 1)
    for i in range(n): s.add_clause([v(i, c) for c in range(5)])
    for i, j in zip(I, J):
        for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    # symmetry: fix the colour of the first edge's endpoints
    if len(I): s.add_clause([v(I[0], 0)]); s.add_clause([v(J[0], 1)])
    ok = s.solve()
    print(f"t={t}: edges {len(I)}  5-colourable: {ok}", flush=True)
