"""bandsat.py — band-graph test for ALL contact-determined rules at one five-contact configuration (agent low5). NUMERICAL (an UNSAT
instance on exact points + DRAT would be a certificate, as crux3's B95). Band fact (crux3, PROVED for four contacts; same proof here):
every pair x, y of Omega5 with |x - y| <= 1 lies in the admissible set contacts ∪ {x, y}, so a fixed rule c : Omega5 -> {1..5} splits all
admissible sets with margin eta iff no monochromatic pair has distance in [1 - eta, 1]. Samples: SPHERE part of the boundary (|x| = sqrt r,
|x - p_a| <= 1) and/or ray boundary points. Usage: bandsat.py CONF.json N_sphere N_ray t1,t2,... seed"""
import numpy as np, sys, json, time
from pysat.solvers import Cadical153
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); NS = int(sys.argv[2]); NR = int(sys.argv[3])
ts = [float(s) for s in sys.argv[4].split(',')]; rng = np.random.default_rng(int(sys.argv[5])); R = np.sqrt(r); t0 = time.time()
def unit(V): return V / np.linalg.norm(V, axis=1, keepdims=True)
S = []
while sum(len(s) for s in S) < NS:
    X = R * unit(rng.normal(size=(200000, 4))); ok = (((X[:, None] - P[None]) ** 2).sum(2) <= 1).all(1); S.append(X[ok])
X = np.vstack(S)[:NS]
if NR:
    U = unit(rng.normal(size=(NR, 4))); s = np.full(NR, R)
    for p in P:
        b = U @ p; s = np.minimum(s, b + np.sqrt(b * b + 1 - r))
    X = np.vstack([X, U * s[:, None]])
n = len(X); nx = (X * X).sum(1); out = {'conf': sys.argv[1], 'r': r, 'n_sphere': NS, 'n_ray': NR}
for t in ts:
    s = Cadical153(); ne = 0; first = None
    for i in range(n):
        s.add_clause([5 * i + c + 1 for c in range(5)])
    for i0 in range(0, n, 1000):
        D2 = nx[i0:i0 + 1000, None] + nx[None] - 2 * X[i0:i0 + 1000] @ X.T
        a, b = np.nonzero((D2 >= t * t) & (D2 <= 1.0))
        for i, j in zip(a + i0, b):
            if i < j:
                ne += 1
                if first is None: first = (int(i), int(j))
                for c in range(5): s.add_clause([-(5 * int(i) + c + 1), -(5 * int(j) + c + 1)])
    if first: s.add_clause([5 * first[0] + 1]); s.add_clause([5 * first[1] + 2])
    res = s.solve(); out[f'band[{t},1]'] = {'edges': ne, 'colourable': bool(res)}; s.delete()
    print(json.dumps(out), flush=True)
out['sec'] = round(time.time() - t0); print(json.dumps(out))
