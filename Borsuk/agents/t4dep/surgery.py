"""surgery.py (agent t4dep): NUMERICAL local test whether NON-CONVEX modifications can improve a power-diagram rule: for every
critical pair (x, y) of a part (distance = the part's diameter, within TOL), the farthest-point distance of the endpoint z from every
other part j.  If some endpoint can join another part j with farthest distance < 1, a small neighbourhood of it can be moved (local
surgery); if every endpoint is >= 1 from every other part, no small non-convex change of that kind helps (local evidence).
Usage: surgery.py q01,..,q23 JSONL [TOL]"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet, omega_parts, starts, maxdist, Body
from cpd import pieces, evaluate
q = [float(v) for v in sys.argv[1].split(',')]; TOL = float(sys.argv[3]) if len(sys.argv) > 3 else 2e-4
X4, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X4, r); U = starts(64, 7)
best = None
for line in open(sys.argv[2]):
    d = json.loads(line)
    if best is None or d['val'] < best['val']: best = d
th = np.array(best['theta']); col = list(best['col']); K = len(col)
v, cm, _ = evaluate(th, col, cen, r2, A0, b0, U); print('rule', best['kind'], K, 'value', round(v, 6), np.round(cm, 6).tolist())
P = pieces(th, col, cen, r2, A0, b0)
def farthest(z, j):
    B = Body(np.r_[z][None, :], np.array([1e-8]), np.zeros((0, 4)), np.zeros(0)); f = 0.0
    for m in range(K):
        if col[m] != j: continue
        b_, _ = maxdist(B, P[m][0], U, maxit=150, xA=z.copy()); f = max(f, b_ - 1e-4)
    return f
for k in range(5):
    M = [m for m in range(K) if col[m] == k]; ends = []
    for a in M:
        for b in M:
            if b < a: continue
            bst, rows = maxdist(P[a][0], P[b][0], U, maxit=150)
            if rows is None: continue
            for row in rows:
                if np.isfinite(row[0]) and row[0] >= cm[k] - TOL:
                    for z in (row[5:9], row[9:13]):
                        if all(np.linalg.norm(z - e) > 1e-4 for e in ends): ends.append(z.copy())
    out = []
    for z in ends:
        fj = [round(farthest(z, j), 5) if j != k else None for j in range(5)]
        out.append((np.round(z, 4).tolist(), fj))
    print('part', k, 'diameter', round(cm[k], 6), 'critical endpoints', len(ends))
    for z, fj in out: print('   z', z, 'farthest in other parts', fj)
