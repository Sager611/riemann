"""sepval.py (agent t4dep): VALUE of rule SEP-1 on a set K: the least T such that K has a 5-colouring with contact p_a coloured a and
no monochromatic pair at distance >= T (SAT bisection over the distinct distances; contacts precoloured, so a point at distance >= T
from p_a avoids colour a automatically).  Compared with COL (unrestricted colourings).  The optimal SEP colouring's max monochromatic
distance is re-checked in exact arithmetic.  Usage: sepval.py OUT.jsonl [NAME ...]"""
import sys, os, json
import numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
OUT = sys.argv[1]; NAMES = sys.argv[2:]


def best(n, I, J, d, pre, allowed=None):
    """smallest max-mono distance; pre: dict vertex -> forced colour; allowed: optional per-vertex colour lists"""
    o = np.argsort(-d); I, J, d = I[o], J[o], d[o]
    def ok(k):
        s = Cadical153(); v = lambda i, c: 5 * i + c + 1
        for i in range(n): s.add_clause([v(i, c) for c in (allowed[i] if allowed is not None else range(5))])
        for i, c in pre.items(): s.add_clause([v(i, c)])
        for a, b in zip(I[:k], J[:k]):
            for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
        if not pre and k > 0: s.add_clause([v(int(I[0]), 0)]); s.add_clause([v(int(J[0]), 1)])
        res = s.solve(); m = s.get_model() if res else None; s.delete()
        return None if not res else np.array([next(c for c in range(5) if m[5 * i + c] > 0) for i in range(n)])
    if ok(len(d)) is not None: return -1.0, ok(len(d))
    lo, hi, col = 0, len(d), ok(0)
    if col is None: return float('inf'), None   # precolouring itself infeasible (far contacts sharing... cannot happen)
    while hi - lo > 1:
        mid = (lo + hi) // 2; c = ok(mid)
        if c is not None: lo, col = mid, c
        else: hi = mid
    return float(d[lo]), col


with open(OUT, 'a') as fo:
    for B in blockers.load_all():
        if NAMES and B['name'] not in NAMES: continue
        X = B['Xf']; n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); fl = 0.5 if n <= 100 else 0.8
        I, J = np.nonzero(np.triu(D >= fl, 1)); d = D[I, J]
        tc, cc = best(n, I, J, d, {}); ts, cs = best(n, I, J, d, {a: a for a in range(5)})
        DC = D[:, :5]; near = np.argsort(DC, 1)
        t2, _ = best(n, I, J, d, {a: a for a in range(5)}, [[x] if x < 5 else sorted(near[x, :2].tolist()) for x in range(n)])
        t3, _ = best(n, I, J, d, {a: a for a in range(5)}, [[x] if x < 5 else sorted(near[x, :3].tolist()) for x in range(n)])
        Pex = B['C'] + B['Y']
        def exact_max(col):
            same = col[I] == col[J]; mx = d[same].max() if same.any() else 0
            cand = [(a, b) for a, b, dd in zip(I[same], J[same], d[same]) if dd >= mx - 1e-6]
            return float(max((blockers.d2(Pex[a], Pex[b]) for a, b in cand), default=Fr(0))) ** 0.5
        rec = {'name': B['name'], 'r': round(B['rf'], 6), 'n': n, 'floor': fl, 'COL': round(max(tc, fl), 6), 'SEP1': round(max(ts, fl), 6), 'SEP2near': round(max(t2, fl), 6), 'SEP3near': round(max(t3, fl), 6),
               'SEP1_exact': round(exact_max(cs), 9) if cs is not None else None}
        print(json.dumps(rec), flush=True); fo.write(json.dumps(rec) + '\n')
