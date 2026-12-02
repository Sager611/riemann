"""colcegar.py — CEGAR search for a contact-determined CONE partition of Omega5 (agent low5). NUMERICAL.
A cone partition assigns x in Omega5 the colour of its direction x/|x| (apex o = 0). Its part diameters are attained at boundary points
X(u) = rho(u) u (|x - y|^2 is convex along each ray), and a boundary pair at distance > 1 forces a unit pair inside the same cone
(continuity along the ray), so the cone partition splits every K with these contacts iff the boundary far graph {|X(u) - X(v)| >= t}
(t < 1) is properly 5-coloured. Loop: 5-colour the sample far graph (CaDiCaL, incremental); colour M fresh test directions by the
nearest sample direction (angular Voronoi); find same-colour test pairs at distance >= t; add the worst ones; repeat.
Usage: colcegar.py CONF.json t N0 M rounds seed OUT.json"""
import numpy as np, sys, json, time
from pysat.solvers import Cadical153
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); t = float(sys.argv[2]); N0 = int(sys.argv[3]); M = int(sys.argv[4])
ROUNDS = int(sys.argv[5]); rng = np.random.default_rng(int(sys.argv[6])); OUT = sys.argv[7]; R = np.sqrt(r); t0 = time.time()
def ray(U):
    s = np.full(len(U), R)
    for p in P:
        b = U @ p; s = np.minimum(s, b + np.sqrt(b * b + 1 - r))
    return U * s[:, None]
def unit(V): return V / np.linalg.norm(V, axis=1, keepdims=True)
S = [unit(rng.normal(size=(N0, 4))), unit(P)]
for a in range(5):
    for b in range(a + 1, 5):
        m = (P[a] + P[b]) / 2; e = unit((P[a] - P[b])[None])[0]; rho = np.sqrt(1 - ((P[a] - P[b]) ** 2).sum() / 4)
        V = unit(rng.normal(size=(60, 4))); V = unit(V - np.outer(V @ e, e)); Y = m + rho * V
        ok = ((Y ** 2).sum(1) <= r) & (((Y[:, None] - P[None]) ** 2).sum(2) <= 1 + 1e-12).all(1)
        if ok.any(): S.append(unit(Y[ok]))
S = np.vstack(S); X = ray(S); n = 0
sol = Cadical153(); var = lambda i, c: int(5 * i + c + 1)
def add_vertices(k_new):
    global n
    for i in range(n, n + k_new):
        sol.add_clause([var(i, c) for c in range(5)])
        if i:
            d = np.linalg.norm(X[:i] - X[i], axis=1)
            for j in np.nonzero(d >= t)[0]:
                for c in range(5): sol.add_clause([-var(i, c), -var(int(j), c)])
    n += k_new
add_vertices(len(S)); hist = []
for rnd in range(ROUNDS):
    if not sol.solve():
        hist.append({'round': rnd, 'n': n, 'status': 'UNSAT'}); print(json.dumps(hist[-1]), flush=True); break
    mod = sol.get_model(); col = np.array([next(c for c in range(5) if mod[5 * i + c] > 0) for i in range(n)])
    T = unit(rng.normal(size=(M, 4))); ct = col[np.concatenate([np.argmax(T[q:q + 2000] @ S.T, axis=1) for q in range(0, M, 2000)])]; Y = ray(T)
    worst = []; vmax = 0.0
    for c in range(5):
        I = np.nonzero(ct == c)[0]; Z = Y[I]
        nz = (Z * Z).sum(1)
        for s0 in range(0, len(I), 500):
            Dm = np.sqrt(np.maximum(nz[s0:s0 + 500, None] + nz[None] - 2 * Z[s0:s0 + 500] @ Z.T, 0))
            vmax = max(vmax, float(Dm.max()) if Dm.size else 0.0)
            a_, b_ = np.nonzero(Dm >= t)
            if len(a_):
                k = np.argsort(-Dm[a_, b_])[:40]; worst += [(float(Dm[a_[q], b_[q]]), int(I[s0 + a_[q]]), int(I[b_[q]])) for q in k]
    hist.append({'round': rnd, 'n': n, 'test_value': round(vmax, 5), 'violations_found': len(worst), 'sec': round(time.time() - t0)})
    print(json.dumps(hist[-1]), flush=True)
    if not worst:
        hist[-1]['status'] = 'NO VIOLATION AT M TEST DIRECTIONS'; break
    worst.sort(reverse=True); add = []; seen = set()
    for dv, i, j in worst:
        for q in (i, j):
            if q not in seen: seen.add(q); add.append(q)
        if len(add) >= 60: break
    S = np.vstack([S, T[add]]); X = ray(S); add_vertices(len(add))
json.dump({'conf': sys.argv[1], 'r': r, 't': t, 'hist': hist, 'S': S.tolist()}, open(OUT, 'w'))
