"""sep1_cegar.py (agent t4dep, Open5 scope, review 1113): EXISTS-FORALL CEGAR for rule SEP-1 on a point pool.
SEP-1: contact p_a coloured a; other points list-coloured from L(x) = {a : |x - p_a| < T}; works on K iff G_T(K) - contacts is L-colourable.
Pool U = contacts + N points of Omega5 (shell samples + points far from 2..4 contacts, which carry short lists).  Master (SAT): an
admissible X ⊆ U (contacts in X, no pair > 1) that defeats every stored pool colouring c (contains a near-diametral pair, |x - y| >= T,
monochromatic under c).  Slave (SAT): L-colour X; UNSAT => X is a counterexample to SEP-1; else the colouring is extended greedily to the
whole pool and stored.  Master UNSAT => SEP-1 works on EVERY admissible subset of the pool (finite evidence, not a proof for all K).
Usage: sep1_cegar.py BLOCKER_NAME T NPOOL ROUNDS SEED OUT_PREFIX"""
import sys, os, json, time, itertools
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
NAME, T, NP, ROUNDS, seed, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
if NAME.endswith('.json'):
    J = json.load(open(NAME)); P = np.array(J['P'], float); r = float(J['r'])
else:
    B = next(b for b in blockers.load_all() if b['name'] == NAME); P = B['Xf'][:5]; r = B['rf']
R = np.sqrt(r); rng = np.random.default_rng(seed)
TOL = 1e-9


def shell(k):
    out = np.zeros((0, 4))
    while len(out) < k:
        Z = rng.normal(size=(max(k, 50) * 6, 4)); Z *= (R * rng.uniform(0.9, 1.0, len(Z)) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
        out = np.vstack([out, Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1 - 1e-12).all(1)]])
    return out[:k]


def typed(F, k):
    """points far (>= T) from the contacts in F: random starts pushed by SLSQP"""
    out = []
    for _ in range(k * 4):
        z0 = shell(1)[0]
        cons = [{'type': 'ineq', 'fun': lambda z, a=a: ((z - P[a]) ** 2).sum() - T * T} for a in F]
        cons += [{'type': 'ineq', 'fun': lambda z: 1 - 1e-9 - ((z - P) ** 2).sum(1)}, {'type': 'ineq', 'fun': lambda z: r - 1e-9 - z @ z}]
        w = rng.normal(size=4)
        res = minimize(lambda z: -(z @ z) + 0.05 * (w @ z), z0, method='SLSQP', constraints=cons, options={'maxiter': 300})
        z = res.x
        if all(np.min(c['fun'](z)) >= -1e-9 for c in cons): out.append(z)
        if len(out) >= k: break
    return out


FRAC = float(os.environ.get('SC_GENERIC', '0.4'))
pts = list(shell(int(NP * FRAC)))
TY = list(itertools.combinations(range(5), 2)) + list(itertools.combinations(range(5), 3)) + list(itertools.combinations(range(5), 4))
for F in TY:
    pts += typed(F, max(2, int(NP * (1 - FRAC) / len(TY))))
U = np.vstack([P, np.array(pts)]); n = len(U)
D = np.sqrt(((U[:, None] - U[None]) ** 2).sum(2)); far = D >= T - TOL; np.fill_diagonal(far, False); inc = D > 1 + TOL
KNEAR = int(os.environ.get('SC_KNEAR', '5'))     # SEP-k: lists restricted to the k nearest contacts (k = 2: a 2-SAT rule)
MERGE = float(os.environ.get('SC_MERGE', '0'))   # SEP-1c: contacts closer than MERGE share one anchored colour; unused colours are free
NEARO = np.argsort(D[:, :5], 1)
cl = list(range(5))
for a in range(5):
    for b in range(a):
        if D[a, b] < MERGE: cl[a] = cl[b]; break
clusters = sorted(set(cl)); colof = {c: i for i, c in enumerate(clusters)}; FREE = list(range(len(clusters), 5))
if MERGE > 0:
    L = [[colof[cl[u]]] if u < 5 else FREE + [colof[c] for c in clusters if not any(far[u, a] for a in range(5) if cl[a] == c)] for u in range(n)]
    print('SEP-1c clusters', [[a for a in range(5) if cl[a] == c] for c in clusters], 'free colours', FREE, flush=True)
else:
    L = [[u] if u < 5 else [a for a in range(5) if not far[u, a] and a in NEARO[u, :KNEAR].tolist()] for u in range(n)]
FP = [(int(a), int(b)) for a, b in zip(*np.nonzero(np.triu(far, 1)))]
print('pool', n, 'far pairs', len(FP), 'incompatible pairs', int(inc.sum() // 2), 'list sizes', np.bincount([len(L[u]) for u in range(5, n)], minlength=6).tolist(), flush=True)
xv = lambda u: u + 1; yid = {p: n + 1 + i for i, p in enumerate(FP)}
M = Cadical153()
for u in range(5): M.add_clause([xv(u)])
for u in range(5, n):
    if not L[u]: M.add_clause([-xv(u)])        # cannot happen in admissible sets? (a point far from all contacts) keep it out
for a, b in zip(*np.nonzero(np.triu(inc, 1))): M.add_clause([-xv(int(a)), -xv(int(b))])
for (a, b), y in yid.items(): M.add_clause([-y, xv(a)]); M.add_clause([-y, xv(b)])


def slave(X):
    Xs = set(X); s = Cadical153(); var = lambda u, c: 5 * u + c + 1
    for u in X:
        s.add_clause([var(u, c) for c in L[u]])
        for c in range(5):
            if c not in L[u]: s.add_clause([-var(u, c)])
    for a, b in FP:
        if a in Xs and b in Xs:
            for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    ok = s.solve(); m = set(v for v in s.get_model() if v > 0) if ok else None; s.delete()
    if not ok: return None
    return {u: next(c for c in range(5) if var(u, c) in m) for u in X}


def extend(col):
    c = dict(col)
    order = sorted((u for u in range(n) if u not in c), key=lambda u: len(L[u]))
    for u in order:
        if not L[u]: c[u] = 0; continue
        cnt = {k: 0 for k in L[u]}
        for v in np.nonzero(far[u])[0]:
            v = int(v)
            if v in c and c[v] in cnt: cnt[c[v]] += 1
        c[u] = min(cnt, key=lambda k: cnt[k])
    return c


log = open(OUT + '.jsonl', 'a'); t0 = time.time(); nst = 0
for rd in range(ROUNDS):
    if not M.solve():
        rec = {'round': rd, 'stored': nst, 'note': 'MASTER UNSAT: SEP-1 works on every admissible subset of the pool', 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    m = set(v for v in M.get_model() if v > 0); X = [u for u in range(n) if xv(u) in m]
    col = slave(X)
    if col is None:
        # is X 5-colourable at all (unrestricted, no contact precolouring)?
        s2 = Cadical153(); Xs = set(X); vv = lambda u, c: 5 * u + c + 1
        for u in X: s2.add_clause([vv(u, c) for c in range(5)])
        for a, b in FP:
            if a in Xs and b in Xs:
                for c in range(5): s2.add_clause([-vv(a, c), -vv(b, c)])
        colok = s2.solve(); s2.delete()
        rec = {'round': rd, 'stored': nst, 'n_X': len(X), 'note': 'COUNTEREXAMPLE: SEP-%d cannot colour X' % KNEAR, 'X_5colourable_unrestricted': colok,
               'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); np.save(OUT + '_cex.npy', U[X]); break
    c = extend(col); mono = [yid[p] for p in FP if c[p[0]] == c[p[1]]]
    M.add_clause(mono); nst += 1
    if rd % 20 == 0:
        rec = {'round': rd, 'stored': nst, 'n_X': len(X), 'mono_pairs': len(mono), 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
