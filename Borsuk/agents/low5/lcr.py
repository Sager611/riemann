"""lcr.py — lens-cap recolouring rule LCR(g, kappa) for five contacts (agent low5). NUMERICAL (alternating supports, lower bounds).
Pieces (all convex: Omega5 ∩ polyhedron), n_ab = p_a/|p_a| + p_b/|p_b|:
  Cap_ab = {<x, n_ab> <= -kappa, <x, n_ab> <= <x, n_cd> for all cd}  -> colour g(ab) in {0..4} minus {a, b}
  V'_c   = {<x, n_ab> >= -kappa for all ab} ∩ Voronoi cell of p_c     -> colour c
Value = max over colours of the max distance between two pieces of that colour (pieces may coincide)."""
import numpy as np, sys, json, itertools, time
sys.path.insert(0, '.')
from fd import maxdist_pieces
V = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(V[i]) & set(V[j])]
def list_colourings():
    lists = [sorted(set(range(5)) - set(v)) for v in V]
    return [c for c in itertools.product(*lists) if all(c[i] != c[j] for i, j in E)]
def pieces(P, kappa):
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True); N = np.array([Ph[a] + Ph[b] for a, b in V])
    kap = np.full(10, kappa) if np.ndim(kappa) == 0 else np.asarray(kappa)
    caps = []
    for i in range(10):
        A = [N[i]] + [N[i] - N[j] for j in range(10) if j != i]; b = [-kap[i]] + [0.0] * 9
        caps.append((np.array(A), np.array(b)))
    vors = []
    for c in range(5):
        A = [-N[i] for i in range(10)] + [P[j] - P[c] for j in range(5) if j != c]; b = list(kap) + [0.0] * 4
        vors.append((np.array(A), np.array(b)))
    return caps, vors
def lcr_value(P, r, g, kappa, nstart=6, iters=20, seed=1, detail=False):
    caps, vors = pieces(P, kappa)
    jobs, tags = [], []
    for c in range(5):
        pcs = [('V', c, vors[c])] + [('C', i, caps[i]) for i in range(10) if g[i] == c]
        for i in range(len(pcs)):
            for j in range(i, len(pcs)):
                jobs.append((pcs[i][2], pcs[j][2])); tags.append((c, pcs[i][:2], pcs[j][:2]))
    d, x, y = maxdist_pieces(P, r, jobs, nstart=nstart, iters=iters, seed=seed)
    k = int(np.argmax(d))
    if detail: return float(d[k]), tags[k], [(tags[i], round(float(d[i]), 4)) for i in np.argsort(-d)[:8]]
    return float(d[k]), tags[k]
if __name__ == '__main__':
    J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']
    cols = list_colourings(); step = int(sys.argv[2]) if len(sys.argv) > 2 else 1; t0 = time.time()
    for kappa in [float(k) for k in (sys.argv[3].split(',') if len(sys.argv) > 3 else ['0.3', '0.45', '0.55', '0.65'])]:
        best = (9, None)
        for gi in range(0, len(cols), step):
            v, tag = lcr_value(P, r, cols[gi], kappa)
            if v < best[0]: best = (v, gi, tag)
        v, tag, top = lcr_value(P, r, cols[best[1]], kappa, nstart=24, iters=30, seed=7, detail=True)
        print(json.dumps({'kappa': kappa, 'best_search': round(best[0], 5), 'gi': best[1], 'g': cols[best[1]], 'recheck': round(v, 5), 'worst': str(tag), 'top': str(top[:4]), 'sec': round(time.time() - t0, 1)}), flush=True)
