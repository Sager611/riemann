r"""walks.py - (NUMERICAL) in the HALF 2-SAT implication graph, count variables x with  not(o_x) ~> o_x  (an odd alternating closed walk
F S F ... F through x) and with  o_x ~> not(o_x)  (S F ... S); UNSAT iff some x has both.  usage: walks.py files..."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
from collections import deque
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q; m = len(Q)
    if m == 0: continue
    k = {int(q): t for t, q in enumerate(Q)}
    sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1)); I, J = Q[I], Q[J]
    tot = [0, 0, 0]; worst = None
    for al in np.arange(0, 180, 3.0):
        hf = ((S.phi - al) % 360) < 180
        adj = [[] for _ in range(2 * m)]
        for i, j in zip(I, J):
            a, b = k[int(i)], k[int(j)]
            if hf[i] == hf[j]: adj[2 * a + 1].append(2 * b); adj[2 * b + 1].append(2 * a)
            if S.same[i, j]: adj[2 * a].append(2 * b + 1); adj[2 * b].append(2 * a + 1)
        def reach(src, dst):
            seen = {src}; dq = deque([src])
            while dq:
                v = dq.popleft()
                if v == dst: return True
                for w in adj[v]:
                    if w not in seen: seen.add(w); dq.append(w)
            return False
        nf = sum(reach(2 * t + 1, 2 * t) for t in range(m))      # not x ~> x
        ns = sum(reach(2 * t, 2 * t + 1) for t in range(m))      # x ~> not x
        both = sum(reach(2 * t + 1, 2 * t) and reach(2 * t, 2 * t + 1) for t in range(m)) if nf and ns else 0
        tot[0] = max(tot[0], nf); tot[1] = max(tot[1], ns); tot[2] = max(tot[2], both)
    print(f'{os.path.basename(f):44s} |Q| {m}: max over alpha of #x with (notx~>x) {tot[0]}, (x~>notx) {tot[1]}, both {tot[2]}', flush=True)
