"""tilecegar.py (agent t4dep): CEGAR search for a barrier against convex 5-partitions (T4-family contact-dependent rules) of
Omega_4 = B(0, sqrt r) ∩ ⋂_i B(q_i, 1) ∩ {z <= 1/2} at the regular four-contact configuration q_i = a(±1,±1,±1,0), r = 3a².
Barrier certificate (if UNSAT): exact rational points S ⊂ Omega_4, far clauses (|p - q|² >= T²: not the same cell), at-least-one
clauses, Radon clauses (6 points spanning R⁴ affinely, unique Radon partition (A, B): A ⊂ cell k and B ⊂ cell l (k ≠ l) is
impossible, since two closed convex cells with disjoint interiors are weakly separated by a hyperplane that would contain all 6).
Then: every partition of Omega_4 into 5 convex sets has a cell of diameter >= T, so (convex cell ∩ Omega_4 contains two points at
distance exactly 1 when T = 1) every contact-dependent rule with 5 convex parts fails at this configuration.
CEGAR: inner = SAT + lazy Radon clauses until a separable colouring; outer = fit a power diagram (LP) to the colouring, sample
Omega_4 densely, add the endpoints of far pairs inside fitted cells.  Usage:
  tilecegar.py a_num a_den T NINIT SEED MAXOUTER OUTPREFIX [NEVAL] [NADD]"""
import sys, json, time, itertools
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
from pysat.solvers import Cadical153

an, ad = int(sys.argv[1]), int(sys.argv[2]); T = Fr(sys.argv[3]); NINIT = int(sys.argv[4]); SEED = int(sys.argv[5])
MAXOUT = int(sys.argv[6]); OUT = sys.argv[7]; NEVAL = int(sys.argv[8]) if len(sys.argv) > 8 else 60000
NADD = int(sys.argv[9]) if len(sys.argv) > 9 else 6
a = Fr(an, ad); r = 3 * a * a; ZT = Fr(1, 2); T2 = T * T; Tf = float(T)
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Q = [tuple(a * s for s in sg) + (Fr(0),) for sg in SG]
import os as _os
if _os.environ.get('CFGQ'):
    # general configuration: exact rational contacts from CFGQ (file: 4 lines of 3 rationals; circumcentre at 0, H = R^3 x {0});
    # r := max |q|^2 (contacts must be concyclic up to rounding: we take the exact maximum so that every q lies in the ball)
    _L = [l.split() for l in open(_os.environ['CFGQ']).read().strip().split('\n')]
    Q = [tuple(Fr(v) for v in l) + (Fr(0),) for l in _L]
    r = max(sum(x * x for x in q) for q in Q)
Qf = np.array([[float(x) for x in q] for q in Q]); rf = float(r); Rf = rf ** 0.5
rng = np.random.default_rng(SEED)
K = 5


def in_omega_exact(p):
    if sum(x * x for x in p) > r: return False
    for q in Q:
        if sum((x - y) ** 2 for x, y in zip(p, q)) > 1: return False
    return p[3] <= ZT


def boundary(n):
    D = rng.normal(size=(n, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); s = np.full(n, Rf)
    for p in Qf:
        dp = D @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    pos = D[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / D[pos, 3]); return D * s[:, None]


def interior(n):
    P = boundary(n); return P * rng.uniform(0, 1, size=(n, 1)) ** 0.25


def exact_point(x):
    for shrink in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5):
        p = tuple(Fr(int(round(v * (1 - shrink) * 2 ** 30)), 2 ** 30) for v in x)
        if in_omega_exact(p): return p
    return None


S = list(Q); Sf = [list(map(float, q)) for q in Q]
sat = Cadical153(); nclauses = [0]; CL = []


def add(cl):
    sat.add_clause(cl); CL.append(cl); nclauses[0] += 1


def var(p, k): return p * K + k + 1


far_set = set()


def add_point(p):
    i = len(S); S.append(p); Sf.append([float(x) for x in p]); add([var(i, k) for k in range(K)])
    X = np.array(Sf[:i]); d2 = ((X - np.array(Sf[i])) ** 2).sum(1)
    for j in np.nonzero(d2 >= float(T2) - 1e-9)[0]:
        j = int(j)
        if sum((x - y) ** 2 for x, y in zip(S[j], p)) >= T2:
            far_set.add((j, i))
            for k in range(K): add([-var(j, k), -var(i, k)])
    return i


for i in range(len(S)): add([var(i, k) for k in range(K)])
pool = boundary(8000); deg = np.zeros(len(pool))
for i0 in range(0, len(pool), 200): deg[i0:i0 + 200] = (((pool[i0:i0 + 200, None, :] - pool[None]) ** 2).sum(2) >= Tf * Tf).sum(1)
cand = pool[np.argsort(-deg)[:NINIT * 3]]; cand = cand[rng.choice(len(cand), NINIT, replace=False)]
for x in cand:
    p = exact_point(x)
    if p is not None: add_point(p)
# symmetry breaking: a clique of mutually far points gets colours 0..K-1
adj = {}
for (i, j) in far_set: adj.setdefault(i, set()).add(j); adj.setdefault(j, set()).add(i)
clq = []
for v in sorted(adj, key=lambda v: -len(adj[v])):
    if all(v in adj[u] for u in clq): clq.append(v)
    if len(clq) == K: break
for c, v in enumerate(clq): add([var(v, c)])
print('init points', len(S), 'far', len(far_set), 'clique', len(clq), 'r', float(r), flush=True)


def radon_exact(idx):
    M = [[S[i][t] for i in idx] for t in range(4)] + [[Fr(1)] * 6]
    A = [row[:] for row in M]; piv = []; rr = 0
    for c in range(6):
        pr = next((i for i in range(rr, 5) if A[i][c] != 0), None)
        if pr is None: continue
        A[rr], A[pr] = A[pr], A[rr]; inv = 1 / A[rr][c]; A[rr] = [x * inv for x in A[rr]]
        for i in range(5):
            if i != rr and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[rr])]
        piv.append(c); rr += 1
    if rr != 5: return None
    free = [c for c in range(6) if c not in piv][0]
    lam = [Fr(0)] * 6; lam[free] = Fr(1)
    for i, c in enumerate(piv): lam[c] = -A[i][free]
    if any(l == 0 for l in lam): return None
    return [idx[t] for t in range(6) if lam[t] > 0], [idx[t] for t in range(6) if lam[t] < 0]


radon_seen = set()


def inner():
    """SAT + lazy Radon clauses until a separable colouring (returns it) or UNSAT (returns None)."""
    while True:
        if not sat.solve(): return None
        model = set(l for l in sat.get_model() if l > 0)
        n = len(S); col = [min(k for k in range(K) if var(p, k) in model) for p in range(n)]
        Xf = np.array(Sf); added = 0
        for k, l in itertools.combinations(range(K), 2):
            Ik = [p for p in range(n) if col[p] == k]; Il = [p for p in range(n) if col[p] == l]
            if not Ik or not Il: continue
            Aeq = np.zeros((6, len(Ik) + len(Il))); Aeq[:4, :len(Ik)] = Xf[Ik].T; Aeq[:4, len(Ik):] = -Xf[Il].T
            Aeq[4, :len(Ik)] = 1; Aeq[5, len(Ik):] = 1
            res = linprog(np.zeros(Aeq.shape[1]), A_eq=Aeq, b_eq=[0, 0, 0, 0, 1, 1], bounds=[(0, None)] * Aeq.shape[1],
                          method='highs-ds')
            if res.status != 0: continue
            sup = [j for j in range(Aeq.shape[1]) if res.x[j] > 1e-12]
            idx = [Ik[j] if j < len(Ik) else Il[j - len(Ik)] for j in sup]
            if len(idx) != 6: continue
            rp = radon_exact(idx)
            if rp is None: continue
            A_, B_ = rp; key = (tuple(sorted(A_)), tuple(sorted(B_)))
            if key in radon_seen: continue
            radon_seen.add(key)
            for k2 in range(K):
                for l2 in range(K):
                    if k2 != l2: add([-var(p, k2) for p in A_] + [-var(q, l2) for q in B_])
            added += 1
        if added == 0: return col


def fit_pd(col):
    """max-margin power diagram (affine argmax) separating the colour classes; returns (W (K x 4), b (K), margin)."""
    Xf = np.array(Sf); n = len(S); nv = 5 * K + 1
    rows = []; rhs = []
    for p in range(n):
        k = col[p]
        for j in range(K):
            if j == k: continue
            row = np.zeros(nv); row[5 * k:5 * k + 4] = -Xf[p]; row[5 * k + 4] = -1; row[5 * j:5 * j + 4] = Xf[p]; row[5 * j + 4] = 1
            row[-1] = 1; rows.append(row); rhs.append(0.0)
    c = np.zeros(nv); c[-1] = -1
    res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(-1, 1)] * (5 * K) + [(None, 1)], method='highs')
    if res.status != 0: return None
    z = res.x; return z[:5 * K].reshape(K, 5)[:, :4], z[:5 * K].reshape(K, 5)[:, 4], z[-1]


EV = np.vstack([boundary(NEVAL), interior(NEVAL // 3)])
log = []; t0 = time.time()
for outer in range(MAXOUT):
    col = inner()
    if col is None:
        print('UNSAT outer', outer, 'points', len(S), 'far', len(far_set), 'radon', len(radon_seen), 'clauses', nclauses[0],
              round(time.time() - t0, 1), 's', flush=True)
        json.dump({'a': [an, ad], 'T': str(T), 'points': [[str(x) for x in p] for p in S], 'clauses': CL, 'result': 'UNSAT'},
                  open(OUT + '_unsat.json', 'w'))
        sys.exit(0)
    fit = fit_pd(col)
    if fit is None or fit[2] <= 1e-9:
        print('outer', outer, 'colouring not PD-separable (margin', None if fit is None else fit[2], ')', flush=True)
        W = None
    else:
        W, b, mg = fit
    if W is None:
        # fallback: pairwise max-margin separators; assign to argmax_k min_l s_kl (convex cells where they overlap the sample)
        Xf = np.array(Sf); sc = np.full((len(EV), K), np.inf)
        for k, l in itertools.permutations(range(K), 2):
            if k > l: continue
            Ik = [p for p in range(len(S)) if col[p] == k]; Il = [p for p in range(len(S)) if col[p] == l]
            if not Ik or not Il: continue
            rows = [np.r_[-Xf[p], Xf[p], -1, 1, 1] for p in Ik] + [np.r_[Xf[p], -Xf[p], 1, -1, 1] for p in Il]
            # max-margin separator w.x + b (w = w+ - w-, b = b+ - b-, |w_i| <= 1): class k side >= delta, class l side <= -delta
            res = linprog(np.r_[np.zeros(10), -1.0], A_ub=np.array(rows), b_ub=np.zeros(len(rows)),
                          bounds=[(0, 1)] * 8 + [(0, 1), (0, 1), (None, 1)], method='highs')
            if res.status != 0: continue
            z = res.x; w = z[:4] - z[4:8]; b0 = z[8] - z[9]; nw = np.abs(w).sum() + 1e-12
            s = (EV @ w + b0) / nw; sc[:, k] = np.minimum(sc[:, k], s); sc[:, l] = np.minimum(sc[:, l], -s)
        sc[np.isinf(sc)] = -1e9
        lab = np.argmax(sc, axis=1)
    else:
        lab = np.argmax(EV @ W.T + b, axis=1)
    worst = 0.0; newpts = []
    for k in range(K):
        P = EV[lab == k]
        if len(P) < 2: continue
        best = []; n2 = (P * P).sum(1)
        for i0 in range(0, len(P), 250):
            d2 = n2[i0:i0 + 250, None] + n2[None] - 2 * (P[i0:i0 + 250] @ P.T)
            ii, jj = np.nonzero(d2 >= Tf * Tf * (1 + 1e-6))
            if len(ii):
                vals = d2[ii, jj]; o = np.argsort(-vals)[:20]
                best += [(vals[t], i0 + ii[t], jj[t]) for t in o]
            worst = max(worst, float(d2.max()) ** 0.5)
        best.sort(reverse=True)
        for v, i, j in best[:NADD]: newpts += [P[i], P[j]]
    added = 0
    for x in newpts:
        p = exact_point(x)
        if p is not None and p not in S: add_point(p); added += 1
    sizes = [sum(1 for c in col if c == k) for k in range(K)]
    print('outer', outer, 'points', len(S), 'far', len(far_set), 'radon', len(radon_seen), 'fitted max diam', round(worst, 5),
          'margin', None if W is None else round(float(fit[2]), 6), 'sizes', sizes, 'added', added, round(time.time() - t0, 1), 's',
          flush=True)
    if added == 0:
        print('NO VIOLATION on the evaluation sample: candidate convex rule (max diam', worst, ')', flush=True)
        np.save(OUT + '_rule.npy', np.c_[W, b] if W is not None else np.zeros(1)); sys.exit(0)
print('MAXOUTER reached', flush=True)
