"""zonecol.py — zone-colouring rule test (agent open5). NUMERICAL exploration.
Rule ZC: contact-determined convex zones Z_i (= power cells of sites S with weights w, intersected with Omega5); after seeing K, colour
the ZONES with 5 colours so that no ACTIVE conflict is monochromatic, where (i, j) is active for K if K has x in Z_i, y in Z_j with
|x - y| >= T. Parts = unions of same-coloured zones; every part then has all pairs < T (uniform margin T).
Sufficient condition (finite, contact-level): every set A of conflict edges that is PAIRWISE jointly realizable (any two edges of A have
far pairs whose four points are pairwise <= 1) admits a proper 5-colouring of the zone graph (zones, A). Here: D[i, j] = max distance
between zones (numerical lower bound), conflict edges = {D >= T}; pairwise realizability by SLSQP; maximal cliques of the compatibility
graph tested for 5-colourability.  Usage: zonecol.py CONF.json T v0 [extra]"""
import numpy as np, sys, os, json, itertools, time
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lpd import load, lens_points, power_cells, Vp
from pc import pieces_maxdist

def zones(P, r, mode, v0):
    L = lens_points(P, r)
    if mode == 'lens15':
        S = np.vstack([P, L]); w = np.r_[np.zeros(5), np.full(10, v0)]
    names = ['C%d' % a for a in range(5)] + ['L%d%d' % ab for ab in Vp]
    return S, w, names

def in_zone_cons(H, P, r, x):
    A, b = H
    return np.r_[b - A @ x, r - x @ x, 1 - ((x - P) ** 2).sum(1)]

def realizable(P, r, Hs, e, f, T, rng, nst=6):
    """exists x in Z_i, y in Z_j (|x-y| >= T), x' in Z_k, y' in Z_l (|x'-y'| >= T), all four pairwise <= 1 ? returns best min-slack."""
    (i, j), (k, l) = e, f
    Z = [Hs[i], Hs[j], Hs[k], Hs[l]]
    def cons(z):
        X = z.reshape(4, 4); out = [in_zone_cons(Z[q], P, r, X[q]) for q in range(4)]
        D2 = ((X[:, None] - X[None]) ** 2).sum(2)
        out.append(np.array([1 - D2[a, c] for a in range(4) for c in range(a + 1, 4)]))
        out.append(np.array([D2[0, 1] - T * T, D2[2, 3] - T * T]))
        return np.concatenate(out)
    best = -1e9
    for s in range(nst):
        z0 = rng.normal(scale=0.3, size=16)
        res = minimize(lambda z: 0.0, z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 300, 'ftol': 1e-10})
        m = cons(res.x).min(); best = max(best, m)
        if best > -1e-7: break
    return best

def bron_kerbosch(adj, n):
    out = []
    def bk(R, Pset, X):
        if not Pset and not X: out.append(R); return
        u = max(Pset | X, key=lambda v: len(adj[v] & Pset)) if (Pset | X) else None
        for v in list(Pset - (adj[u] if u is not None else set())):
            bk(R | {v}, Pset & adj[v], X & adj[v]); Pset = Pset - {v}; X = X | {v}
    bk(set(), set(range(n)), set())
    return out

def colourable(nz, edges, k=5):
    adj = [set() for _ in range(nz)]
    for a, b in edges:
        if a == b: return False
        adj[a].add(b); adj[b].add(a)
    order = sorted(range(nz), key=lambda v: -len(adj[v])); col = {}
    def rec(t):
        if t == nz: return True
        v = order[t]
        for c in range(k):
            if all(col.get(u) != c for u in adj[v]):
                col[v] = c
                if rec(t + 1): return True
                del col[v]
        return False
    return rec(0)

if __name__ == '__main__':
    P, r = load(sys.argv[1]); T = float(sys.argv[2]); v0 = float(sys.argv[3]); rng = np.random.default_rng(1); t0 = time.time()
    S, w, names = zones(P, r, 'lens15', v0); Hs = power_cells(S, w); n = len(S)
    balls = (np.vstack([np.zeros(4), P]), np.r_[r, np.ones(5)]); R = np.sqrt(r)
    hints = [(0.85 * S[i], 0.3 * R) if i < 5 else (0.95 * S[i], 0.15 * R) for i in range(n)]
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    d, XY, feas, X0 = pieces_maxdist(balls, Hs, hints, pairs, 12, 25, 3)
    D = np.full((n, n), -1.0)
    for q, (i, j) in enumerate(pairs): D[i, j] = D[j, i] = d[q]
    self_bad = [names[i] for i in range(n) if D[i, i] >= T]
    C = [(i, j) for i in range(n) for j in range(i + 1, n) if D[i, j] >= T]
    print(json.dumps({'r': r, 'T': T, 'v0': v0, 'empty': [names[i] for i in range(n) if not feas[i]], 'self_conflicts': self_bad,
                      'n_conflicts': len(C), 'conflicts': [names[i] + '-' + names[j] + ':%.3f' % D[i, j] for i, j in C]}), flush=True)
    m = len(C); adj = [set() for _ in range(m)]; npair = 0
    for a in range(m):
        for b in range(a + 1, m):
            s = realizable(P, r, Hs, C[a], C[b], T, rng); npair += 1
            if s > -1e-7: adj[a].add(b); adj[b].add(a)
    cl = bron_kerbosch(adj, m)
    bad = [sorted(A) for A in cl if not colourable(n, [C[e] for e in A])]
    print(json.dumps({'compat_pairs': sum(len(a) for a in adj) // 2, 'of': m * (m - 1) // 2, 'max_cliques': len(cl),
                      'max_clique_size': max(len(A) for A in cl) if cl else 0, 'noncolourable_cliques': len(bad),
                      'example_bad': [[names[C[e][0]] + '-' + names[C[e][1]] for e in bad[0]]] if bad else None,
                      'sec': round(time.time() - t0, 1)}), flush=True)
