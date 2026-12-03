"""sepc.py (agent t4dep): SEP-1 with CLUSTERED anchors (for light / near-coincident contacts): contacts closer than DMERGE share one
anchored colour (cluster colour); the colours left unused by the clusters are FREE (allowed for every point); a point's list = free
colours + anchored colours of clusters none of whose contacts is near-diametral to it.  Reports L-colourability (SAT) on .npy sets
(contacts first).  Usage: sepc.py T DMERGE FILE.npy [...]"""
import sys, os
import numpy as np
from pysat.solvers import Cadical153
T, DM = float(sys.argv[1]), float(sys.argv[2])
for f in sys.argv[3:]:
    X = np.load(f); n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    cl = list(range(5))
    for a in range(5):
        for b in range(a):
            if D[a, b] < DM: cl[a] = cl[b]; break
    clusters = sorted(set(cl)); col_of = {c: i for i, c in enumerate(clusters)}; free = list(range(len(clusters), 5))
    L = []
    for x in range(n):
        if x < 5: L.append([col_of[cl[x]]]); continue
        L.append(free + [col_of[c] for c in clusters if not any(far[x, a] for a in range(5) if cl[a] == c)])
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n):
        s.add_clause([v(i, c) for c in L[i]])
        for c in range(5):
            if c not in L[i]: s.add_clause([-v(i, c)])
    for a, b in zip(*np.nonzero(np.triu(far, 1))):
        for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
    print(os.path.basename(f), 'n', n, 'clusters', len(clusters), 'free colours', len(free), 'SEP-1c colourable:', s.solve())
