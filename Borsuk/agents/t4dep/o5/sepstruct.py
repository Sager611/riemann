"""sepstruct.py (agent t4dep): component structure of G_T(K) - S for candidate separators S defined by far-contact types
(F(x) = contacts at distance >= T from x).  S1 = contacts; S2 = contacts + {|F| >= 1}; S3 = contacts + {|F| = 0}; S4 = contacts + {|F| >= 2}.
For each: number of remaining vertices, largest component size, whether all components are bipartite, max degree.
Usage: sepstruct.py T NAME [NAME ...]"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
from sep import components
T = float(sys.argv[1]); names = sys.argv[2:]


def bipartite(vs, adj):
    col = {}
    for s in vs:
        if s in col: continue
        col[s] = 0; st = [s]
        while st:
            u = st.pop()
            for w in adj[u]:
                if w not in col: col[w] = 1 - col[u]; st.append(w)
                elif col[w] == col[u]: return False
    return True


for B in blockers.load_all():
    if B['name'] not in names: continue
    X = B['Xf']; n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    nF = far[:, :5].sum(1); out = []
    for tag, keep in (('S1', lambda x: x >= 5), ('S2', lambda x: x >= 5 and nF[x] == 0), ('S3', lambda x: x >= 5 and nF[x] >= 1),
                      ('S4', lambda x: x >= 5 and nF[x] <= 1)):
        V = [x for x in range(n) if keep(x)]; Vs = set(V)
        adj = {x: [int(y) for y in np.nonzero(far[x])[0] if int(y) in Vs] for x in V}
        E = [(x, y) for x in V for y in adj[x] if x < y]
        comps = components(n, E); comps = [c for c in comps if c[0] in Vs]
        big = max((len(c) for c in comps), default=0); bip = all(bipartite(c, adj) for c in comps)
        out.append('%s: |V| %d, largest comp %d, all bipartite %s, max deg %d' % (tag, len(V), big, bip, max((len(adj[x]) for x in V), default=0)))
    print(B['name'], 'r %.4f T %.2f' % (B['rf'], T)); print('    ' + '\n    '.join(out))
