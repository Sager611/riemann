#!/usr/bin/env python3
"""sqadv.py (agent crux3): exact-compatible adversary for Lemma SQ (sign-quotient colouring) at the four-contact crux.
crux4: r = 1/3, contacts q_i = (1/3)(+-1,+-1,+-1) even, Omega = B(0, 1/sqrt3) cap_i B(q_i, 1) cap {x4 <= 1/2}.
Closed classes: caps Z_i = Omega cap B(q_i, RHO0); sign classes S_sigma = {x in Omega minus the open caps : sigma_i mu_i >= 0, sigma_5 x4 >= 0}.
X admissible: X subset Omega, all pairwise distances <= 1, contacts in X. Quotient Q(X): classes a != b adjacent iff X has a unit pair
(|x - x'| = 1 within EPS) with x in a, x' in b (closed classes: every class containing the point counts).
Loop: 5-colour Q(X) (SAT); if UNSAT -> Lemma SQ fails for X (print, save). Else find a kill: a unit pair between two classes of the
same colour, made of one new point z and an existing x' (mode 1) or two new points (mode 2), with every other distance <= 1 - GAP
(no accidental unit pairs) and all points inside Omega; add it; repeat. STALL if no kill is found for the current colouring.
Usage: sqadv.py SEED MAXPTS OUTPREFIX [NSTART]"""
import sys, json, time, itertools, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Glucose4
SEED, MAXPTS, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; NST = int(sys.argv[4]) if len(sys.argv) > 4 else 4
rng = np.random.default_rng(SEED)
r = 1 / 3; R = np.sqrt(r); RHO0 = 0.05; EPS = 1e-9; GAP = 1e-7; TOL = 1e-11; M0 = 1e-5
S4 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
Q = np.c_[S4 / 3, np.zeros(4)]
Minv = np.linalg.inv(np.vstack([Q[:, :3].T, np.ones(4)]))
def mu(v): return Minv @ np.r_[v[:3], 1.0]
def omega(v): return np.r_[r - v @ v, 1 - np.sum((Q - v) ** 2, 1), 0.5 - v[3]]
SIGNS = list(itertools.product((1, -1), repeat=5))
NAMES = ['Z%d' % i for i in range(4)] + ['S' + ''.join('+' if s > 0 else '-' for s in sg) for sg in SIGNS]
import os
REFINED = os.environ.get('REFINED', '0') == '1'
# refined pieces (SQ'): P_k, F_{i,j}, E_{ij,k}, each with a side h in {+1, -1}; conditions as lists of (coefficient vector on mu, sign of z)
RP = []          # entries: (name, mu_conditions as list of (a in R^4) meaning a.mu >= 0, side)
if REFINED:
    for h in (1, -1):
        hs = '+' if h > 0 else '-'
        for k in range(4):
            conds = [np.eye(4)[m] for m in range(4)] + [np.eye(4)[k] - np.eye(4)[j] for j in range(4) if j != k]
            RP.append(('P%d%s' % (k, hs), conds, h))
        for i in range(4):
            for j in range(4):
                if j == i: continue
                conds = [-np.eye(4)[i]] + [np.eye(4)[m] for m in range(4) if m != i] + [np.eye(4)[j] - np.eye(4)[l] for l in range(4) if l not in (i, j)]
                RP.append(('F%d,%d%s' % (i, j, hs), conds, h))
        for i, j in itertools.combinations(range(4), 2):
            k, l = [m for m in range(4) if m not in (i, j)]
            for a, b in ((k, l), (l, k)):
                conds = [-np.eye(4)[i], -np.eye(4)[j], np.eye(4)[a], np.eye(4)[b], np.eye(4)[a] - np.eye(4)[b]]
                RP.append(('E%d%d,%d%s' % (i, j, a, hs), conds, h))
    NAMES = ['Z%d' % i for i in range(4)] + [p[0] for p in RP]
def classes(v):
    out = []
    dq = np.sqrt(np.sum((Q - v) ** 2, 1))
    for i in range(4):
        if dq[i] <= RHO0 + TOL: out.append(i)
    if REFINED:
        if np.all(dq >= RHO0 - TOL):
            m = mu(v)
            for k, (nm, conds, h) in enumerate(RP):
                if all(a @ m >= -TOL for a in conds) and h * v[3] >= -TOL: out.append(4 + k)
        return out
    if np.all(dq >= RHO0 - TOL):
        m = mu(v)
        for k, sg in enumerate(SIGNS):
            if all(sg[i] * m[i] >= -TOL for i in range(4)) and sg[4] * v[3] >= -TOL: out.append(4 + k)
    return out
def cls_cons(a, v):
    """inequalities (>= 0) placing v strictly inside class a"""
    if a < 4: return np.r_[(RHO0 - M0) ** 2 - np.sum((v - Q[a]) ** 2)]
    if REFINED:
        nm, conds, h = RP[a - 4]; m = mu(v)
        return np.r_[[c @ m - M0 for c in conds], h * v[3] - M0, np.sum((Q - v) ** 2, 1) - (RHO0 + M0) ** 2]
    sg = SIGNS[a - 4]; m = mu(v)
    return np.r_[[sg[i] * m[i] - M0 for i in range(4)], sg[4] * v[3] - M0, np.sum((Q - v) ** 2, 1) - (RHO0 + M0) ** 2]
# class-conflict table (pieces4.py at crux4, no caps): only sign-class pairs whose max distance exceeds 1 can ever be adjacent
import os
GAM = json.load(open(os.environ.get('GAMMA', 'Borsuk/agents/crux3/out/pieces_third.json')))
def pname(a):
    if a < 4: return None
    sg = SIGNS[a - 4]; neg = [i for i in range(4) if sg[i] < 0]; h = '+' if sg[4] > 0 else '-'
    if len(neg) == 0: return 'P' + h
    if len(neg) == 1: return 'F%d%s' % (neg[0], h)
    if len(neg) == 2: return 'E%d%d%s' % (neg[0], neg[1], h)
    return 'EMPTY'
GAMB = json.load(open(os.environ['GAMMAB'])) if REFINED else None
def gam(a, b):
    if a < 4 or b < 4: return 9.0
    if REFINED:
        na, nb = NAMES[a], NAMES[b]
        if na[-1] != nb[-1]: return 9.0                      # cross-side pairs: allowed
        pa, pb = na[:-1], nb[:-1]
        if pa.startswith('P') or pb.startswith('P'): return 0.0   # P pieces have no same-side conflicts
        return GAMB['table'].get(pa + '|' + pb, GAMB['table'].get(pb + '|' + pa, 0.0))
    pa, pb = pname(a), pname(b)
    if 'EMPTY' in (pa, pb): return 0.0
    return GAM['table'].get(pa + '|' + pb, GAM['table'].get(pb + '|' + pa, 0.0))
X = [q for q in Q]                      # contacts
CANDMAX = int(os.environ.get('CANDMAX', '80')); EXIST = int(os.environ.get('EXIST', '6'))
if os.environ.get('RESUME'):
    X = [x for x in np.load(os.environ['RESUME'])]
    assert np.allclose(np.array(X[:4]), Q)
def unit_pairs(X):
    A = np.array(X); D = np.sqrt(np.sum((A[:, None] - A[None]) ** 2, 2))
    iu = np.triu_indices(len(A), 1); m = np.abs(D[iu] - 1) <= EPS
    return list(zip(iu[0][m], iu[1][m])), D
def quotient(X):
    pairs, D = unit_pairs(X); C = [classes(x) for x in X]; E = set()
    for i, j in pairs:
        for a in C[i]:
            for b in C[j]:
                assert a != b, ('unit pair inside one class', i, j, NAMES[a])
                E.add((min(a, b), max(a, b)))
    return E, C, D
def colour(E, verts):
    s = Glucose4(); idx = {v: k for k, v in enumerate(verts)}; var = lambda v, c: idx[v] * 5 + c + 1
    for v in verts: s.add_clause([var(v, c) for c in range(5)])
    for a, b in E:
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if not s.solve(): return None
    m = set(l for l in s.get_model() if l > 0)
    return {v: next(c for c in range(5) if var(v, c) in m) for v in verts}
def sample_in(a, n=2000):
    """random points of Omega inside class a (rejection)"""
    P = rng.normal(size=(n, 4)) * 0.35
    if a < 4: P = Q[a] + rng.normal(size=(n, 4)) * RHO0 / 2
    ok = [p for p in P if np.min(omega(p)) > 1e-9 and np.min(cls_cons(a, p)) > 0]
    return ok
def try_kill(a, b, X, col):
    A = np.array(X)
    def far_ok(v, skip=None):
        d2 = np.sum((A - v) ** 2, 1)
        if skip is not None: d2 = np.delete(d2, skip)
        return (1 - GAP) ** 2 - d2
    # mode 1: new z in a, existing x' in b
    Cs = [classes(x) for x in X]
    exist_b = [k for k in range(len(X)) if b in Cs[k]]
    rng.shuffle(exist_b)
    for k in exist_b[:EXIST]:
        xp = A[k]
        for _ in range(NST):
            d = rng.normal(size=4); d /= np.linalg.norm(d); z0 = xp + d
            cons = [{'type': 'eq', 'fun': lambda v: np.sum((v - xp) ** 2) - 1},
                    {'type': 'ineq', 'fun': lambda v: np.r_[omega(v) - 1e-10, cls_cons(a, v), far_ok(v, skip=k)]}]
            res = minimize(lambda v: 0.0, z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-14})
            v = res.x
            if abs(np.sum((v - xp) ** 2) - 1) < 1e-13 and np.min(cons[1]['fun'](v)) >= 0:
                return [v]
    # mode 2: two new points
    Pa, Pb = sample_in(a, 600), sample_in(b, 600)
    if not Pa or not Pb: return None
    for _ in range(NST):
        z0 = np.r_[Pa[rng.integers(len(Pa))], Pb[rng.integers(len(Pb))]]
        cons = [{'type': 'eq', 'fun': lambda w: np.sum((w[:4] - w[4:]) ** 2) - 1},
                {'type': 'ineq', 'fun': lambda w: np.r_[omega(w[:4]) - 1e-10, omega(w[4:]) - 1e-10, cls_cons(a, w[:4]), cls_cons(b, w[4:]),
                                                         far_ok(w[:4]), far_ok(w[4:])]}]
        res = minimize(lambda w: 0.0, z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-14})
        w = res.x
        if abs(np.sum((w[:4] - w[4:]) ** 2) - 1) < 1e-13 and np.min(cons[1]['fun'](w)) >= 0:
            return [w[:4], w[4:]]
    return None
t0 = time.time(); result = 'MAXPTS'; hist = []
while len(X) < MAXPTS:
    E, C, D = quotient(X)
    assert D.max() <= 1 + 1e-12 and all(np.min(omega(x)) >= -1e-10 for x in X)
    verts = sorted(set(a for cl in C for a in cl))
    col = colour(E, verts)
    if col is None: result = 'UNSAT'; break
    cand = [(a, b) for a, b in itertools.combinations(verts + [v for v in range(len(NAMES)) if v not in verts], 2)
            if col.get(a, -1) == col.get(b, -2) or (a not in col) != (b not in col)]
    # prefer pairs of existing classes with equal colours; also allow a new class (uncoloured) paired with any class
    cand = [(a, b) for a, b in cand if (a, b) not in E and a != b and gam(a, b) > 1 + 1e-6]
    rng.shuffle(cand)
    cand.sort(key=lambda p: (p[0] not in col) + (p[1] not in col))
    killed = None
    for a, b in cand[:CANDMAX]:
        for (u, w) in ((a, b), (b, a)):
            k = try_kill(u, w, X, col)
            if k is not None: killed = (u, w, k); break
        if killed: break
    if killed is None: result = 'STALL'; break
    X.extend(killed[2]); hist.append((NAMES[killed[0]], NAMES[killed[1]], len(killed[2])))
    if len(hist) % 10 == 0:
        print(json.dumps({'N': len(X), 'Qedges': len(E), 'classes': len(verts), 'last': hist[-1], 'sec': round(time.time() - t0, 1)}), flush=True)
E, C, D = quotient(X)
verts = sorted(set(a for cl in C for a in cl))
np.save(OUT + '_X.npy', np.array(X)); json.dump({'result': result, 'E': [[NAMES[a], NAMES[b]] for a, b in sorted(E)], 'hist': hist}, open(OUT + '_Q.json', 'w'))
print(json.dumps({'result': result, 'N': len(X)}), flush=True)
# chromatic number of G(X) itself (unit graph), for comparison
pairs, _ = unit_pairs(X)
s = Glucose4(); var = lambda i, c: int(i) * 5 + int(c) + 1
for i in range(len(X)): s.add_clause([var(i, c) for c in range(5)])
for i, j in pairs:
    for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
gx5 = s.solve()
print(json.dumps({'result': result, 'N': len(X), 'unit_pairs': len(pairs), 'Qedges': len(E), 'classes': [NAMES[v] for v in verts],
                  'maxdist': float(D.max()), 'G(X)_5colourable': bool(gx5), 'sec': round(time.time() - t0, 1)}), flush=True)
np.save(OUT + '_X.npy', np.array(X)); json.dump({'E': [[NAMES[a], NAMES[b]] for a, b in sorted(E)], 'hist': hist}, open(OUT + '_Q.json', 'w'))
