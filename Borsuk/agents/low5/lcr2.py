"""lcr2.py — lens-cap recolouring v2 (agent low5). NUMERICAL. Caps around the ten lens points L_ab (support points of Omega5 in direction
-(p_a/|p_a| + p_b/|p_b|)): C_ab = Omega5 ∩ {<x, n_ab> >= |L_ab| - delta} (n_ab = L_ab/|L_ab|), coloured g(ab) in T_ab = {0..4} \ {a,b}
(g a list colouring of the Petersen graph); the rest V'_c = Voronoi cell c ∩ {<x, n_ab> <= |L_ab| - delta for all ab}, colour c.
Overlapping caps: priority by larger <x, n_ab> - |L_ab| (extra halfspaces). Value = max over colours of max distance between two
pieces of that colour.  Usage: lcr2.py CONF.json [deltas] [step]"""
import numpy as np, sys, json, itertools, time
sys.path.insert(0, '.')
from fd import maxdist_pieces
from scipy.optimize import minimize
Vp = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]
def list_colourings():
    lists = [sorted(set(range(5)) - set(v)) for v in Vp]
    return [c for c in itertools.product(*lists) if all(c[i] != c[j] for i, j in E)]
def lens_points(P, r):
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True); out = []
    cons = [{'type': 'ineq', 'fun': lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]}]
    for a, b in Vp:
        u = -(Ph[a] + Ph[b]); best = None
        for s in range(4):
            res = minimize(lambda x: -u @ x, 0.1 * np.random.default_rng(s).normal(size=4), method='SLSQP', constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
            if best is None or -res.fun > -best.fun: best = res
        out.append(best.x)
    return np.array(out)
def pieces(P, L, delta):
    N = L / np.linalg.norm(L, axis=1, keepdims=True); kap = np.linalg.norm(L, axis=1) - delta
    caps = []
    for i in range(10):
        A = [-N[i]] + [N[j] - N[i] for j in range(10) if j != i]; b = [-kap[i]] + [kap[j] - kap[i] for j in range(10) if j != i]
        caps.append((np.array(A), np.array(b)))       # <x, n_i> >= kap_i and (<x,n_i> - kap_i) >= (<x,n_j> - kap_j)
    vors = []
    for c in range(5):
        A = [N[i] for i in range(10)] + [P[j] - P[c] for j in range(5) if j != c]; b = list(kap) + [0.0] * 4
        vors.append((np.array(A), np.array(b)))
    return caps, vors
def value(P, r, L, g, delta, nstart=6, iters=20, detail=False):
    caps, vors = pieces(P, L, delta); jobs, tags = [], []
    for c in range(5):
        pcs = [('V', c, vors[c])] + [('C', i, caps[i]) for i in range(10) if g[i] == c]
        for i in range(len(pcs)):
            for j in range(i, len(pcs)):
                jobs.append((pcs[i][2], pcs[j][2])); tags.append((c, pcs[i][:2], pcs[j][:2]))
    d, x, y = maxdist_pieces(P, r, jobs, nstart=nstart, iters=iters, seed=3)
    k = int(np.argmax(d))
    if detail: return float(d[k]), [(tags[i], round(float(d[i]), 4)) for i in np.argsort(-d)[:6]]
    return float(d[k]), tags[k]
if __name__ == '__main__':
    J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']
    deltas = [float(t) for t in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0.02, 0.05, 0.1]
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 13
    L = lens_points(P, r); cols = list_colourings(); t0 = time.time()
    for delta in deltas:
        best = (9, None)
        for gi in range(0, len(cols), step):
            v, tag = value(P, r, L, cols[gi], delta)
            if v < best[0]: best = (v, gi)
        v, top = value(P, r, L, cols[best[1]], delta, nstart=20, iters=30, detail=True)
        print(json.dumps({'delta': delta, 'best': round(best[0], 5), 'recheck': round(v, 5), 'g': cols[best[1]], 'top': str(top[:4]), 'sec': round(time.time() - t0, 1)}), flush=True)
