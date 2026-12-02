"""beta5bis.py — float bisection of beta5(X) = min over 5-colourings of the max monochromatic distance (agent low5; NUMERICAL;
certify the bracket with exactify5.py + betacert5.py). Usage: beta5bis.py X1.npy [X2.npy ...]"""
import sys, json, numpy as np
from pysat.solvers import Cadical153
def col_ok(D, t):
    n = len(D); I, J = np.nonzero(np.triu(D >= t, 1)); s = Cadical153()
    for i in range(n): s.add_clause([5 * i + c + 1 for c in range(5)])
    for a, b in zip(I.tolist(), J.tolist()):
        for c in range(5): s.add_clause([-(5 * a + c + 1), -(5 * b + c + 1)])
    if len(I): s.add_clause([5 * int(I[0]) + 1]); s.add_clause([5 * int(J[0]) + 2])
    ok = s.solve(); s.delete(); return ok
for f in sys.argv[1:]:
    X = np.load(f)[:, :4]; G = X @ X.T; nx = np.diag(G); D = np.sqrt(np.maximum(nx[:, None] + nx[None] - 2 * G, 0))
    lo, hi = 0.80, 1.0   # invariant: not colourable at lo? check
    if col_ok(D, lo): print(json.dumps({'set': f, 'beta5_below': lo})); continue
    for _ in range(9):
        mid = (lo + hi) / 2
        if col_ok(D, mid): hi = mid
        else: lo = mid
    print(json.dumps({'set': f.split('/')[-1], 'n': len(X), 'beta5_in': [round(lo, 4), round(hi, 4)]}), flush=True)
