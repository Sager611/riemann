"""lpd.py — lens power diagrams (agent open5). NUMERICAL (alternating supports = lower bounds on max distances).

Rule LPD(w, phi) for a five-contact configuration (P, r), Omega5 = B(0, sqrt r) ∩ ⋂ B(p_a, 1):
  15 sites: contacts p_0..p_4 and lens sites q_ab = t * L_ab (L_ab = support point of Omega5 in direction -(p̂_a + p̂_b));
  power cells with weights w (15 numbers); colour(contact cell a) = a, colour(lens cell ab) = phi(ab) ∉ {a, b} (Petersen list colouring).
Value = max over colours of the max distance between two pieces of that colour (a piece = cell ∩ Omega5).
For fixed w all pairwise piece distances are computed once; the best phi over all 4368 list colourings is then exact (vectorised).
Usage: lpd.py CONF.json [mode]   (CONF: {"P": 5x4, "r": float} or a low5 cert file with exact "contacts"/"R")."""
import numpy as np, sys, os, json, itertools, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pc import pieces_maxdist
from scipy.optimize import minimize

Vp = list(itertools.combinations(range(5), 2))
PET = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(Vp[i]) & set(Vp[j])]

def load(path):
    J = json.load(open(path))
    if 'contacts' in J:
        P = np.array([[float(Fr(t)) for t in p] for p in J['contacts']]); r = float(Fr(J['R']))
    else:
        P = np.array(J['P'], float); r = float(J['r'])
    return P, r

def list_colourings():
    lists = [sorted(set(range(5)) - set(v)) for v in Vp]
    G = [c for c in itertools.product(*lists) if all(c[i] != c[j] for i, j in PET)]
    return np.array(G, int)

def lens_points(P, r):
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True); out = []
    cons = [{'type': 'ineq', 'fun': lambda x: np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]}]
    for a, b in Vp:
        u = -(Ph[a] + Ph[b]); u /= np.linalg.norm(u); best = None
        for s in range(3):
            x0 = 0.3 * np.sqrt(r) * u + 0.05 * np.random.default_rng(s).normal(size=4)
            res = minimize(lambda x: -u @ x, x0, method='SLSQP', constraints=cons, options={'ftol': 1e-14, 'maxiter': 500})
            if best is None or -res.fun > -best.fun: best = res
        out.append(best.x)
    return np.array(out)

def power_cells(S, w):
    """cells {x : 2<x, s_j - s_i> <= |s_j|^2 - |s_i|^2 - w_j + w_i for all j != i}"""
    n = len(S); n2 = (S ** 2).sum(1); Hs = []
    for i in range(n):
        J = [j for j in range(n) if j != i]
        A = 2 * (S[J] - S[i]); b = n2[J] - n2[i] - w[J] + w[i]
        Hs.append((A, b))
    return Hs

def pair_table(P, r, S, w, nstart=6, iters=20, seed=1, hints=None):
    Hs = power_cells(S, w); n = len(S); pairs = [(i, j) for i in range(n) for j in range(i, n)]
    balls = (np.vstack([np.zeros(4), P]), np.r_[r, np.ones(5)])
    if hints is None:
        R = np.sqrt(r)
        hints = [(0.85 * S[i], 0.3 * R) if i < 5 else (0.95 * S[i], 0.15 * R) for i in range(n)]
    d, XY, feas, X0 = pieces_maxdist(balls, Hs, hints, pairs, nstart, iters, seed)
    D = np.full((n, n), -1.0); X = {}
    for k, (i, j) in enumerate(pairs):
        D[i, j] = D[j, i] = d[k]; X[(i, j)] = (XY[k, :4], XY[k, 4:])
    return D, X

def best_colouring(D, G):
    """D (15x15) piece distances (-1 = empty piece). Sites 0..4 contacts, 5..14 lens ab. Returns (value, gi)."""
    base = max(D[c, c] for c in range(5))
    base = max(base, max(D[5 + i, 5 + i] for i in range(10)))
    # lens-contact: lens i coloured G[:, i] -> distance D[5+i, G]
    lc = np.max(np.stack([D[5 + i, G[:, i]] for i in range(10)], 1), 1)
    ll = np.full(len(G), -1.0)
    for i in range(10):
        for j in range(i + 1, 10):
            same = G[:, i] == G[:, j]
            ll = np.where(same, np.maximum(ll, D[5 + i, 5 + j]), ll)
    v = np.maximum(np.maximum(lc, ll), base)
    k = int(np.argmin(v))
    return float(v[k]), k

def value(P, r, L, w, t, G, nstart=6, iters=20, seed=1):
    S = np.vstack([P, t * L])
    D, X = pair_table(P, r, S, w, nstart, iters, seed)
    v, k = best_colouring(D, G)
    return v, k, D

if __name__ == '__main__':
    P, r = load(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else 'scan'
    G = list_colourings(); L = lens_points(P, r); t0 = time.time()
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
    print(json.dumps({'conf': sys.argv[1], 'r': r, 'lam': np.round(lam, 4).tolist(), 'nG': len(G),
                      'lens_norm2': np.round((L ** 2).sum(1), 4).tolist(),
                      'lens_dist_contacts': np.round(np.sqrt(((L[:, None, :] - P[None]) ** 2).sum(2)), 3).tolist()}), flush=True)
    # baseline: contact cells only (Voronoi) — lens sites with -inf weight
    best = (9, None)
    for t in [1.0, 0.9, 0.8]:
        for v0 in [0.0, -0.05, -0.1, -0.15, -0.2, -0.3]:
            w = np.r_[np.zeros(5), np.full(10, v0)]
            v, k, D = value(P, r, L, w, t, G)
            print(json.dumps({'t': t, 'v0': v0, 'value': round(v, 5), 'gi': k, 'g': G[k].tolist(), 'sec': round(time.time() - t0, 1)}), flush=True)
            if v < best[0]: best = (v, (t, v0))
    if mode == 'opt':
        t, v0 = best[1]
        x0 = np.r_[np.zeros(4), np.full(10, v0), t]
        def f(x):
            w = np.r_[0.0, x[:4], x[4:14]]
            v, k, D = value(P, r, L, w, x[14], G)
            return v
        res = minimize(f, x0, method='Nelder-Mead', options={'maxfev': int(sys.argv[3]) if len(sys.argv) > 3 else 400, 'xatol': 1e-4, 'fatol': 1e-5, 'initial_simplex': None})
        w = np.r_[0.0, res.x[:4], res.x[4:14]]
        v, k, D = value(P, r, L, w, res.x[14], G, nstart=20, iters=30, seed=7)
        print(json.dumps({'opt': round(float(res.fun), 5), 'recheck': round(v, 5), 'x': np.round(res.x, 5).tolist(), 'g': G[k].tolist(), 'sec': round(time.time() - t0, 1)}), flush=True)
