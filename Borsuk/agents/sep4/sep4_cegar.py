"""sep4_cegar.py (agent sep4): EXISTS-FORALL CEGAR for rule SEP4c(delta, T) on a point pool (four contacts, Open4).
Pool U = 4 contacts + N points of Omega4 = B(0, sqrt r) ∩ ⋂ B(p_a, 1), all strictly inside the ball (so every subset containing the
contacts keeps the smallest ball, the 4-contact representation and has no 3-contact representation): shell samples, points pushed
to the sphere while far (>= T) from a prescribed set F of contacts (|F| = 1..3; short lists), optional extra pool (npy, filtered).
Master (SAT): admissible X ⊆ U (contacts in X, no pair > 1) defeating every stored pool colouring (some far pair monochromatic).
Slave (SAT): SEP4-colour X; UNSAT => X is a counterexample to SEP4 (saved); else extend the colouring to the pool (min-conflict
greedy) and store it.  Master UNSAT => SEP4 colours EVERY admissible subset of the pool (finite evidence; numerical: float pool).
Usage: sep4_cegar.py CONF.json T DELTA NPOOL ROUNDS SEED OUT_PREFIX [EXTRA.npy]"""
import sys, os, json, time, itertools
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S
CONF, T, DELTA, NP, ROUNDS, seed, OUT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
EXTRA = sys.argv[8] if len(sys.argv) > 8 else None
J = json.load(open(CONF)); P = np.array(J['P'], float)[:4]; r = float(J['r'])
R = np.sqrt(r); rng = np.random.default_rng(seed); m = 4
TOL = 1e-9
INSIDE = r - 1e-7          # strictly inside the ball


def ok(z):
    return z @ z <= INSIDE and (((z - P) ** 2).sum(1) <= 1 - 1e-9).all()


def shell(k, lo=0.9):
    out = np.zeros((0, 4))
    while len(out) < k:
        Z = rng.normal(size=(max(k, 50) * 6, 4)); Z *= (R * rng.uniform(lo, 1.0, len(Z)) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
        Z = Z[(Z * Z).sum(1) <= INSIDE]
        out = np.vstack([out, Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1 - 1e-9).all(1)]])
    return out[:k]


def typed(F, k):
    """points far (>= T) from the contacts in F, pushed outward: random starts + SLSQP"""
    out = []
    for _ in range(k * 4):
        z0 = shell(1)[0]
        cons = [{'type': 'ineq', 'fun': lambda z, a=a: ((z - P[a]) ** 2).sum() - T * T - 1e-6} for a in F]
        cons += [{'type': 'ineq', 'fun': lambda z: 1 - 1e-6 - ((z - P) ** 2).sum(1)}, {'type': 'ineq', 'fun': lambda z: INSIDE - 1e-6 - z @ z}]
        w = rng.normal(size=4)
        res = minimize(lambda z: -(z @ z) + 0.05 * (w @ z), z0, method='SLSQP', constraints=cons, options={'maxiter': 300})
        z = res.x
        if all(np.min(c['fun'](z)) >= -1e-8 for c in cons) and ok(z) and all(((z - P[a]) ** 2).sum() >= T * T for a in F):
            out.append(z)
        if len(out) >= k:
            break
    return out


FRAC = float(os.environ.get('SC_GENERIC', '0.4'))
pts = list(shell(int(NP * FRAC)))
TY = [F for k in (1, 2, 3) for F in itertools.combinations(range(m), k)]
nty = {}
for F in TY:
    got = typed(F, max(2, int(NP * (1 - FRAC) / len(TY))))
    nty[''.join(map(str, F))] = len(got); pts += got
KPLE = int(os.environ.get('SC_PLEPOOL', '0'))     # PLE4 adversarial points: deep polar caps + slab rims, on the sphere
if KPLE > 0:
    Nn0 = np.linalg.svd(P)[2][3]; Bv = np.linalg.svd(P)[2][:3]; bet = float(os.environ.get('SC_SLAB', '0.3'))
    got = []
    while len(got) < 2 * KPLE:
        u = rng.normal(size=3); u /= np.linalg.norm(u)
        if len(got) % 2 == 0:
            tt0 = rng.uniform(bet + 1e-4, np.sqrt(r) * 0.999) * (1 if rng.random() < 0.5 else -1)
        else:
            tt0 = rng.uniform(max(bet - 0.04, 0), bet) * (1 if rng.random() < 0.5 else -1)
        z = np.sqrt(max(INSIDE - tt0 * tt0, 0)) * (u @ Bv) + tt0 * Nn0
        if ok(z):
            got.append(z)
    pts += got; nty['ple'] = len(got)
if EXTRA:
    E = np.load(EXTRA)[:, :4]
    E = np.array([z * min(1.0, np.sqrt(INSIDE / max(z @ z, 1e-30))) for z in E])   # sphere points moved strictly inside
    E = np.array([z for z in E if ok(z) and not any(np.allclose(z, p, atol=1e-6) for p in P)])
    if len(E):
        pts += list(E)
    nty['extra'] = len(E)
U = np.vstack([P, np.array(pts)]); n = len(U)
n2 = (U * U).sum(1); D2 = n2[:, None] + n2[None] - 2 * (U @ U.T)
far = D2 >= (T - TOL) ** 2; np.fill_diagonal(far, False); inc = D2 > (1 + TOL) ** 2; del D2
L, cl, k = S.sep4_lists(U, m, T, DELTA)
SLAB = float(os.environ.get('SC_SLAB', '-1'))     # PLE4: freeze the slab |t| <= SLAB by nearest contact (singleton lists)
if SLAB >= 0:
    Nn = np.linalg.svd(P)[2][3]; tt = U @ Nn
    nfrozen = 0
    for u in range(m, n):
        if abs(tt[u]) <= SLAB:
            a = int(np.argmax(U[u] @ P.T)); L[u] = [cl[a]]; nfrozen += 1
    print('PLE4 slab', SLAB, 'frozen points', nfrozen, 'patch points', n - m - nfrozen, flush=True)
lam = S.weights(P)
print('conf', CONF, 'r', r, 'weights', np.round(lam, 4).tolist(), 'clusters', cl, 'T', T, 'delta', DELTA, flush=True)
FP = [(int(a), int(b)) for a, b in zip(*np.nonzero(np.triu(far, 1))) if a >= m and b >= m]
print('pool', n, 'typed', nty, 'far pairs', len(FP), 'incompatible pairs', int(inc.sum() // 2),
      'list sizes', np.bincount([len(L[u]) for u in range(m, n)], minlength=6).tolist(), flush=True)
xv = lambda u: u + 1
M = Cadical153()
for u in range(m):
    M.add_clause([xv(u)])
for u in range(m, n):
    if not L[u]:
        M.add_clause([-xv(u)])
for a, b in zip(*np.nonzero(np.triu(inc, 1))):
    M.add_clause([-xv(int(a)), -xv(int(b))])
for i, (a, b) in enumerate(FP):
    y = n + 1 + i; M.add_clause([-y, xv(a)]); M.add_clause([-y, xv(b)])
FPa = np.array(FP, np.int32).reshape(-1, 2); del FP
farC = far[:m].copy(); farN = far; farN[:, :m] = False; farN[:m, :] = False


def slave(X):
    Xs = np.array([u for u in X if u >= m], int)
    sub = np.triu(farN[np.ix_(Xs, Xs)], 1); ii, jj = np.nonzero(sub)
    return S.list_colour([int(u) for u in Xs], zip(Xs[ii], Xs[jj]), L)


LS_PASSES = int(os.environ.get('SC_LS', '4'))


def extend(col):
    """min-conflict extension of the slave colouring to the pool (X's colours fixed), then local search on the rest"""
    c = -np.ones(n, int)
    for u, v in col.items():
        c[u] = v
    order = sorted((u for u in range(m, n) if c[u] < 0), key=lambda u: len(L[u]))
    for u in order:
        nb = c[farN[u]]; cnt = np.bincount(nb[nb >= 0], minlength=5)
        c[u] = min(L[u], key=lambda kk: (cnt[kk], rng.random()))
    for it in range(LS_PASSES):
        ch = 0
        for u in order:
            cnt = np.bincount(c[farN[u]][c[farN[u]] >= 0], minlength=5)
            best = min(L[u], key=lambda kk: (cnt[kk], rng.random()))
            if cnt[best] < cnt[c[u]]:
                c[u] = best; ch += 1
        if not ch:
            break
    return c


log = open(OUT + '.jsonl', 'a'); t0 = time.time(); nst = 0
LIM = float(os.environ.get('SC_SECONDS', '1800'))
for rd in range(ROUNDS):
    if time.time() - t0 > LIM:
        rec = {'round': rd, 'stored': nst, 'note': 'TIME LIMIT (no verdict)', 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    if not M.solve():
        rec = {'round': rd, 'stored': nst, 'note': 'MASTER UNSAT: SEP4 colours every admissible subset of the pool', 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    mm = set(v for v in M.get_model() if v > 0); X = [u for u in range(n) if xv(u) in mm]
    col = slave(X)
    if col is None:
        Xa = np.array(X, int); sub = np.triu(farN[np.ix_(Xa, Xa)], 1); ii, jj = np.nonzero(sub)
        E2 = [(int(Xa[i]), int(Xa[j])) for i, j in zip(ii, jj)] + [(a, int(u)) for a in range(m) for u in X if u >= m and farC[a, u]]
        E2 += [(a, b) for a in range(m) for b in range(a + 1, m) if farC[a, b]]
        Lall = [list(range(5)) for _ in range(n)]
        colok = S.list_colour(X, E2, Lall) is not None
        rec = {'round': rd, 'stored': nst, 'n_X': len(X), 'note': 'COUNTEREXAMPLE: SEP4 cannot colour X', 'X_5colourable_unrestricted': colok,
               'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n')
        np.save(OUT + '_cex.npy', U[X]); np.save(OUT + '_pool.npy', U); json.dump({'X': [int(u) for u in X], 'conf': CONF, 'T': T, 'delta': DELTA}, open(OUT + '_cex.json', 'w'))
        break
    c = extend(col); mono = (n + 1 + np.nonzero(c[FPa[:, 0]] == c[FPa[:, 1]])[0]).tolist()
    if not mono:
        rec = {'round': rd, 'stored': nst, 'note': 'POOL COLOURING: one SEP4 colouring of the whole pool (all subsets coloured)', 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    M.add_clause(mono); nst += 1
    if rd % 20 == 0:
        rec = {'round': rd, 'stored': nst, 'n_X': len(X), 'mono_pairs': len(mono), 'sec': round(time.time() - t0)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
