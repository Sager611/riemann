"""adm.py (agent t4dep, Open5 scope): ADMISSION TEST of set-dependent colouring families on the exact blockers (blockers.py).
Families (value = max monochromatic distance; a family passes a blocker iff its value < 1):
  COL  unrestricted 5-colourings (the ceiling beta5 of ANY set-dependent rule): SAT bisection over the distinct distances (pysat);
       the optimal colouring is re-checked EXACTLY (Fractions) -> 'col_exact2' = exact max monochromatic squared distance.
  FAN  regular simplex fan, rotation AND apex chosen per K (random search + Nelder-Mead; numerical upper bound on the family's best).
  PD   5-cell affine-max (power) diagram, all 25 parameters per K (Nelder-Mead from the best fan; numerical upper bound).
Usage: adm.py OUT.jsonl [EXACT_NAME ...]   (env ADM_NRAND, ADM_NM)"""
import sys, os, json, time
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
OUT = sys.argv[1]; FILT = sys.argv[2:]
NRAND = int(os.environ.get('ADM_NRAND', '20000')); NNM = int(os.environ.get('ADM_NM', '24'))
E5 = np.eye(5) - 0.2; U_, S_, _ = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)


def dist(X):
    G = X @ X.T; n2 = np.diag(G); return np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * G, 0))


def sat_col(n, I, J, d, lo_idx=0):
    """smallest threshold t among {0} u d such that the graph {pairs with distance > t} is 5-colourable; returns (t, colouring)."""
    from pysat.solvers import Cadical153
    order = np.argsort(-d); I, J, d = I[order], J[order], d[order]
    def colourable(k):  # edges = first k pairs (distances > d[k] when distinct)
        s = Cadical153(); v = lambda i, c: 5 * i + c + 1
        for i in range(n): s.add_clause([v(i, c) for c in range(5)])
        for a, b in zip(I[:k], J[:k]):
            for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
        if k > 0: s.add_clause([v(int(I[0]), 0)]); s.add_clause([v(int(J[0]), 1)])
        ok = s.solve(); m = s.get_model() if ok else None; s.delete()
        if not ok: return None
        col = np.zeros(n, int)
        for i in range(n):
            for c in range(5):
                if m[5 * i + c] > 0: col[i] = c; break
        return col
    # find the largest k (number of top pairs forced bichromatic) such that colourable; ties: extend k over equal distances
    lo, hi = 0, len(d)  # colourable(lo) True (no edges); find max k colourable
    best = colourable(0)
    if colourable(hi) is not None: return -1.0, colourable(hi)   # every pair above the floor bichromatic: value < floor
    while hi - lo > 1:
        mid = (lo + hi) // 2; c = colourable(mid)
        if c is not None: lo, best = mid, c
        else: hi = mid
    return float(d[lo]), best   # pairs 0..lo-1 bichromatic, pair lo (distance d[lo]) monochromatic in every colouring of 0..lo


def fan_eval_factory(X, I, J, d, floor):
    order = np.argsort(-d); I, J, d = I[order], J[order], d[order]
    def val_lab(lab):
        same = lab[I] == lab[J]
        k = np.argmax(same)
        return float(d[k]) if same[k] else floor
    def fan(p):
        A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; Q = expm(A)
        lab = np.argmax((X - p[6:10]) @ (V5 @ Q.T).T, 1); return val_lab(lab)
    def pd(z):
        W = z[:20].reshape(5, 4); b = z[20:]; lab = np.argmax(X @ W.T + b, 1); return val_lab(lab)
    return fan, pd


def run(B, rng):
    X = B['Xf']; n = len(X); D = dist(X); t0 = time.time()
    floor = 0.5 if n <= 100 else 0.8
    I, J = np.nonzero(np.triu(D >= floor, 1)); d = D[I, J]
    res = {'name': B['name'], 'src': B['src'], 'r': B['rf'], 'n': n, 'floor': floor, 'npairs': int(len(d))}
    tcol, col = sat_col(n, I, J, d)
    # exact re-check of the colouring
    P = B['C'] + B['Y']; same = col[I] == col[J]; mx = d[same].max() if same.any() else 0.0
    cand = [(a, b) for a, b, dd in zip(I[same], J[same], d[same]) if dd >= mx - 1e-6]
    ex = max((blockers.d2(P[a], P[b]) for a, b in cand), default=Fr(0))
    if tcol < 0: tcol = floor
    res.update(col=round(tcol, 6), col_exact2=str(ex) if len(str(ex)) < 60 else float(ex), col_exact_float=float(ex) ** 0.5, t_col=round(time.time() - t0, 1))
    fan, pd = fan_eval_factory(X, I, J, d, floor)
    cand = []
    for _ in range(NRAND):
        p = np.r_[rng.normal(size=6) * 2.0, rng.normal(size=4) * 0.05]; cand.append((fan(p), p))
    cand.sort(key=lambda t: t[0]); best = cand[0]
    for v0, p0 in cand[:NNM]:
        r_ = minimize(fan, p0, method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-7, 'fatol': 1e-8})
        if r_.fun < best[0]: best = (r_.fun, r_.x)
    res['fan'] = round(best[0], 6)
    A = np.zeros((4, 4)); A[iu] = best[1][:6]; A = A - A.T; Q = expm(A); W = V5 @ Q.T; z0 = np.r_[W.ravel(), -(W @ best[1][6:10])]
    bp = (pd(z0), z0)
    for k in range(6):
        zs = bp[1] + (rng.normal(size=25) * 0.02 if k else 0)
        r_ = minimize(pd, zs, method='Nelder-Mead', options={'maxiter': 6000, 'xatol': 1e-8, 'fatol': 1e-9, 'adaptive': True})
        if r_.fun < bp[0]: bp = (r_.fun, r_.x)
    res['pd'] = round(bp[0], 6); res['t'] = round(time.time() - t0, 1)
    return res


rng = np.random.default_rng(1)
with open(OUT, 'a') as fo:
    for B in blockers.load_all():
        if FILT and B['name'] not in FILT: continue
        r = run(B, rng); print(json.dumps(r), flush=True); fo.write(json.dumps(r) + '\n'); fo.flush()
