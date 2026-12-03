"""sepgreedy.py (agent t4dep): does a GREEDY SEP-1 colouring work?  Contacts precoloured (p_a -> a); other points processed in a fixed
order, each taking a free colour of its list L(x) = {a : |x - p_a| < T} not used by already-coloured near-diametral neighbours.
Orders: 'norm' (|x| decreasing), 'list' (list size increasing, then |x| decreasing).  Choice: 'near' (free colour whose contact is
nearest), 'far' (free colour whose contact is farthest).  A greedy rule that never gets stuck would reduce Lemma SEP to a LOCAL lemma
(each point keeps a free colour).  Usage: sepgreedy.py T [NAME ...]"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]
res = {}
for B in blockers.load_all():
    if names and B['name'] not in names: continue
    X = B['Xf']; n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    L = [[x] if x < 5 else [a for a in range(5) if not far[x, a]] for x in range(n)]; nrm = np.linalg.norm(X, axis=1)
    for oname in ('norm', 'list'):
        order = sorted(range(5, n), key=(lambda x: -nrm[x]) if oname == 'norm' else (lambda x: (len(L[x]), -nrm[x])))
        for cname in ('near', 'far'):
            col = {a: a for a in range(5)}; stuck = 0
            for x in order:
                used = set(col[y] for y in np.nonzero(far[x])[0] if int(y) in col)
                free = [a for a in L[x] if a not in used]
                if not free: stuck += 1; continue
                col[x] = min(free, key=lambda a: D[x, a]) if cname == 'near' else max(free, key=lambda a: D[x, a])
            res.setdefault((oname, cname), []).append((B['name'], stuck))
for k, v in res.items():
    bad = [(nm, s) for nm, s in v if s]
    print('order %-5s choice %-5s: stuck on %d of %d sets %s' % (k[0], k[1], len(bad), len(v), bad[:6]))
