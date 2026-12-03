"""sepadv.py (agent t4dep, Open5 scope, review 1113): greedy ADVERSARY against SEP-1 (contacts coloured 0..4; every other point x
list-coloured from L(x) = {a : |x - p_a| < T}; SEP-1 works on K iff G_T(K) - contacts is L-colourable).
Loop: SAT gives an L-colouring c of the current set X (contacts first); sample candidate points z in Omega5 compatible with X
(|z - x| <= 1 for all x in X); z is BLOCKING if every colour of L(z) is used by a point of X at distance >= T from z; add the most
blocking candidate (after local polishing); repeat until SEP-1 is UNSAT (counterexample) or no blocking point exists (stuck).
NUMERICAL (floating point, tolerance 1e-9).  Usage: sepadv.py BLOCKER_NAME T ROUNDS NCAND SEED OUT_PREFIX"""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
from sep import list_colour, components
NAME, T, ROUNDS, NC, seed, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
B = next(b for b in blockers.load_all() if b['name'] == NAME); P = B['Xf'][:5]; r = B['rf']; R = np.sqrt(r)
rng = np.random.default_rng(seed); TOL = 1e-9


def sep1(X):
    n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - TOL; np.fill_diagonal(far, False)
    L = [list(range(5)) if x < 5 else [a for a in range(5) if not far[x, a]] for x in range(n)]
    E = [(int(a), int(b)) for a, b in zip(*np.nonzero(np.triu(far, 1))) if a >= 5 and b >= 5]
    col = {a: a for a in range(5)}
    for c in components(n, E):
        if c[0] < 5 and len(c) == 1: continue
        cs = [v for v in c if v >= 5]
        if not cs: continue
        cc = list_colour(cs, [(a, b) for a, b in E if a in cs], L)
        if cc is None: return None, L
        col.update(cc)
    return col, L


def score(Z, X, col):
    """for candidates Z: (free colours count f, margin): f = #colours c in L(z) with no X-point of colour c at distance >= T;
    returned as a single float: -f + 0.5 * tanh(10 * m) where m = min over available colours of (max distance to colour c) - T"""
    Dz = np.sqrt(((Z[:, None] - X[None]) ** 2).sum(2)); colv = np.array([col[i] for i in range(len(X))])
    S = np.full(len(Z), np.inf); F = np.zeros(len(Z))
    for c in range(5):
        Lc = Dz[:, c] < T - TOL
        m = Dz[:, colv == c].max(1)
        S = np.where(Lc, np.minimum(S, m - T), S); F += (Lc & (m < T - TOL))
    S = np.where(np.isinf(S), 1.0, S)
    return -F + 0.5 * np.tanh(10 * S)


def feasible_samples(X, k):
    out = []
    while sum(len(o) for o in out) < k:
        Z = rng.normal(size=(4000, 4)); Z *= (R * rng.uniform(0.85, 1.0, 4000) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
        ok = (((Z[:, None, :] - X[None]) ** 2).sum(2) <= 1 - 1e-12).all(1); out.append(Z[ok])
    return np.vstack(out)[:k]


def polish(z0, X, col):
    def f(z): return -score(z[None], X, col)[0]
    cons = [{'type': 'ineq', 'fun': lambda z: 1 - 1e-9 - ((X - z) ** 2).sum(1)}, {'type': 'ineq', 'fun': lambda z: r - 1e-9 - z @ z}]
    res = minimize(f, z0, method='SLSQP', constraints=cons, options={'maxiter': 200})
    z = res.x
    if (((X - z) ** 2).sum(1) <= 1).all() and z @ z <= r: return z
    return z0


X = P.copy(); log = open(OUT + '.jsonl', 'a'); t0 = time.time()
NSEED = int(os.environ.get('SA_SEED_PTS', '30'))
for _ in range(NSEED):      # seed: random compatible shell points
    z = feasible_samples(X, 1)[0]; X = np.vstack([X, z])
for rd in range(ROUNDS):
    col, L = sep1(X)
    if col is None:
        rec = {'round': rd, 'n': len(X), 'note': 'SEP-1 UNSAT: counterexample set found', 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); np.save(OUT + '_cex.npy', X); break
    Z = feasible_samples(X, NC); S = score(Z, X, col); order = np.argsort(-S)
    best_z, best_s = None, -np.inf
    for i in order[:6]:
        z = polish(Z[i], X, col); sc = score(z[None], X, col)[0]
        if sc > best_s: best_z, best_s = z, sc
    rec = {'round': rd, 'n': len(X), 'free_colours': int(np.ceil(-best_s - 1e-9)) if best_s < 0 else 0, 'score': round(float(best_s), 4),
           'sec': round(time.time() - t0)}
    if best_s < -1.5:
        rec['note'] = 'stuck: every candidate keeps >= 2 free colours'; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n')
        np.save(OUT + '_stuck.npy', X); break
    X = np.vstack([X, best_z]); print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
    if rd % 25 == 24: np.save(OUT + '_X.npy', X)
np.save(OUT + '_X.npy', X)
