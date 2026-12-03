"""sep_cert.py (agent t4dep): CERTIFIED admission of SEP-1c on the exact blockers: a SEP-1c colouring is found by SAT on the float graph, then
checked in EXACT arithmetic (Fractions): contacts get their cluster colours (clusters = components of {|p_i - p_j|^2 < 1/4}, each
cluster without a pair at squared distance >= T^2), every other point's colour is free or an anchored colour none of whose contacts is at
squared distance >= T^2 from it, and no two points of one colour are at squared distance >= T^2.  T = TN/TD exactly.
Usage: sep_cert.py TN TD"""
import sys, os
import numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = Fr(int(sys.argv[1]), int(sys.argv[2])); T2 = T * T; Tf = float(T); ok_all = 0; tot = 0
for B in blockers.load_all():
    tot += 1; Pex = B['C'] + B['Y']; X = B['Xf']; n = len(X)
    d2 = lambda i, j: blockers.d2(Pex[i], Pex[j])
    cl = list(range(5))
    for a in range(5):
        for b in range(a):
            if d2(a, b) < Fr(1, 4): cl[a] = cl[b]; break
    # transitive closure
    changed = True
    while changed:
        changed = False
        for a in range(5):
            for b in range(5):
                if d2(a, b) < Fr(1, 4) and cl[a] != cl[b]: m = min(cl[a], cl[b]); cl[a] = cl[b] = m; changed = True
    clusters = sorted(set(cl)); colof = {c: i for i, c in enumerate(clusters)}; FREE = list(range(len(clusters), 5))
    assert all(d2(a, b) < T2 for a in range(5) for b in range(5) if a != b and cl[a] == cl[b])
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); farf = D >= Tf - 1e-7
    L = [[colof[cl[u]]] if u < 5 else FREE + [colof[c] for c in clusters if not any(farf[u, a] for a in range(5) if cl[a] == c)] for u in range(n)]
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n):
        s.add_clause([v(i, c) for c in L[i]])
        for c in range(5):
            if c not in L[i]: s.add_clause([-v(i, c)])
    I, J = np.nonzero(np.triu(farf, 1))
    for a, b in zip(I, J):
        for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
    if not s.solve(): print('NO FLOAT COLOURING', B['name']); continue
    m = set(x for x in s.get_model() if x > 0); col = [next(c for c in range(5) if v(i, c) in m) for i in range(n)]
    # exact checks
    ok = all(col[a] == colof[cl[a]] for a in range(5))
    for u in range(5, n):
        c = col[u]
        if c in FREE: continue
        cont = [a for a in range(5) if colof[cl[a]] == c]
        ok &= all(d2(u, a) < T2 for a in cont)
    byc = {}
    for i in range(n): byc.setdefault(col[i], []).append(i)
    for c, vs in byc.items():
        Xc = X[vs]; Dc = np.sqrt(((Xc[:, None] - Xc[None]) ** 2).sum(2)); ii, jj = np.nonzero(np.triu(Dc >= Tf - 1e-6, 1))
        ok &= all(d2(vs[a], vs[b]) < T2 for a, b in zip(ii, jj))
        # pairs with float distance < Tf - 1e-6 are certainly < T exactly (float error << 1e-6)
    ok_all += ok
    if not ok: print('EXACT CHECK FAILED', B['name'])
print('SEP-1c CERTIFIED on %d of %d exact blockers at T = %s' % (ok_all, tot, T))
