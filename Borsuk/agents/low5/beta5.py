"""beta5.py — sampled beta5(Omega5): 5-colourability of the far graph {|x - y| >= t} on boundary samples of the outer body (agent low5).
NUMERICAL (UNSAT on exact points would certify beta5 >= t; SAT is evidence that a non-convex contact-determined 5-partition exists).
Usage: beta5.py CONF.json N t1,t2,.. seed"""
import numpy as np, sys, json, time
from pysat.solvers import Cadical153
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; N = int(sys.argv[2]); ts = [float(s) for s in sys.argv[3].split(',')]
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 1); R = np.sqrt(r); t0 = time.time()
def ray(U):
    t = np.full(len(U), R)
    for p in P:
        b = U @ p; t = np.minimum(t, b + np.sqrt(b * b + 1 - r))
    return U * t[:, None]
U = rng.normal(size=(N, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); X = ray(U)
# extra samples on the lens circles S(p_a,1) ∩ S(p_b,1) ∩ B(0,R) (where far pairs live)
L = []
for a in range(5):
    for b in range(a + 1, 5):
        m = (P[a] + P[b]) / 2; e = (P[a] - P[b]); e /= np.linalg.norm(e); rho = np.sqrt(1 - ((P[a] - P[b]) ** 2).sum() / 4)
        V = rng.normal(size=(N // 5, 4)); V -= np.outer(V @ e, e); V /= np.linalg.norm(V, axis=1, keepdims=True)
        Y = m + rho * V
        ok = ((Y ** 2).sum(1) <= r) & (((Y[:, None] - P[None]) ** 2).sum(2) <= 1 + 1e-12).all(1)
        L.append(Y[ok])
X = np.vstack([X] + L + [P]); n = len(X)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
out = {'conf': sys.argv[1], 'n': int(n), 'diam': round(float(D.max()), 4)}
for t in ts:
    I, Jj = np.nonzero(np.triu(D >= t, 1))
    s = Cadical153()
    for i in range(n): s.add_clause([int(5 * i + c + 1) for c in range(5)])
    for a, b in zip(I, Jj):
        for c in range(5): s.add_clause([-int(5 * a + c + 1), -int(5 * b + c + 1)])
    if len(I): s.add_clause([int(5 * I[0] + 1)]); s.add_clause([int(5 * Jj[0] + 2)])
    ok = s.solve(); out[f't={t}'] = {'edges': int(len(I)), 'colourable': bool(ok)}
    print(json.dumps(out), flush=True)
out['sec'] = round(time.time() - t0); print(json.dumps(out))
