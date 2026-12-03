"""barrier_seed.py (agent t4dep): exact barrier against convex 5-partitions of Omega at the regular configuration
q_i = a(±1,±1,±1,0) (a rational, r = 3a²), SEEDED by the critical set of the optimal T4-shaped rule (cap {x4 <= C*} + Voronoi cylinders).
Points: critical endpoints of every part (maxdist rows within TOL of the part's diameter), their S4 images, the contacts; exact rational
points of Omega (moved inward); clauses: at-least-one colour, far pairs (|x - y|² >= T²) not in one colour, Radon clauses found lazily
(exact; see tilecegar.py).  UNSAT => every partition of Omega into 5 convex sets has a set with two points at distance >= T.
Usage: barrier_seed.py a_num a_den T TOL MAXIT OUTPREFIX [EXTRA_JITTER_COPIES]"""
import sys, os, json, time, itertools
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import omega_parts, starts, maxdist
from cpd import pieces, evaluate

an, ad = int(sys.argv[1]), int(sys.argv[2]); T = Fr(sys.argv[3]); TOL = float(sys.argv[4]); MAXIT = int(sys.argv[5]); OUT = sys.argv[6]
NJ = int(sys.argv[7]) if len(sys.argv) > 7 else 0
a = Fr(an, ad); r = 3 * a * a; T2 = T * T
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Q = [tuple(a * s for s in sg) + (Fr(0),) for sg in SG]
Xf = np.array([[float(a) * s for s in sg] for sg in SG]); rf = float(r)
cen, r2, A0, b0 = omega_parts(Xf, rf); U = starts(64, 7); LAM = 400.0
def rule(C):
    th = np.zeros((5, 5)); th[0] = [0, 0, 0, -LAM, LAM * C]
    for i in range(4): th[1 + i, :3] = Xf[i] / np.linalg.norm(Xf[i])
    return th
col = list(range(5))
def val(C): return evaluate(rule(C), col, cen, r2, A0, b0, U)
lo, hi = -0.45, 0.1; g = (np.sqrt(5) - 1) / 2
Cs = np.linspace(lo, hi, 23); vs = [val(C)[0] for C in Cs]; i = int(np.argmin(vs)); lo, hi = Cs[max(i - 1, 0)], Cs[min(i + 1, 22)]
for _ in range(40):
    c1, c2 = hi - g * (hi - lo), lo + g * (hi - lo)
    if val(c1)[0] < val(c2)[0]: hi = c2
    else: lo = c1
Cst = 0.5 * (lo + hi); v, cm, _ = val(Cst)
print('r %.6f optimum C %.6f value %.6f parts %s' % (rf, Cst, v, np.round(cm, 6).tolist()), flush=True)
P = pieces(rule(Cst), col, cen, r2, A0, b0); ends = []
for k in range(5):
    bst, rows = maxdist(P[k][0], P[k][0], U, maxit=200)
    for row in rows:
        if np.isfinite(row[0]) and row[0] >= cm[k] - TOL:
            for z in (row[5:9], row[9:13]):
                if all(np.linalg.norm(z - e) > 1e-5 for e in ends): ends.append(z.copy())
print('critical endpoints', len(ends), flush=True)
G = []
for perm in itertools.permutations(range(3)):
    for sg in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
        M = np.zeros((4, 4)); M[3, 3] = 1
        for i in range(3): M[i, perm[i]] = sg[i]
        G.append(M)
pts = []
for z in ends:
    for M in G:
        w = M @ z
        if all(np.linalg.norm(w - e) > 1e-5 for e in pts): pts.append(w)
rng = np.random.default_rng(1)
base = list(pts)
for _ in range(NJ):
    for z in base: pts.append(z + 0.002 * rng.normal(size=4))
print('orbit points', len(base), 'with jitter', len(pts), flush=True)
inner = np.array([0, 0, 0, -0.05])
def in_omega_exact(p):
    if sum(x * x for x in p) > r: return False
    for q in Q:
        if sum((x - y) ** 2 for x, y in zip(p, q)) > 1: return False
    return p[3] <= Fr(1, 2)
S = [tuple(q) for q in Q]
for z in pts:
    for t in (1e-9, 1e-8, 1e-7, 1e-6):
        w = z + t * (inner - z); p = tuple(Fr(int(round(v * 2 ** 32)), 2 ** 32) for v in w)
        if in_omega_exact(p):
            if p not in S: S.append(p)
            break
n = len(S); Sf = np.array([[float(x) for x in p] for p in S])
far = [(i, j) for i in range(n) for j in range(i + 1, n) if sum((x - y) ** 2 for x, y in zip(S[i], S[j])) >= T2]
print('exact points', n, 'far pairs', len(far), flush=True)
K = 5
def var(p, k): return p * K + k + 1
sat = Cadical153(); CL = []
def add(cl): sat.add_clause(cl); CL.append(cl)
for p in range(n): add([var(p, k) for k in range(K)])
for (i, j) in far:
    for k in range(K): add([-var(i, k), -var(j, k)])
adj = {i: set() for i in range(n)}
for (i, j) in far: adj[i].add(j); adj[j].add(i)
clq = []
for v_ in sorted(range(n), key=lambda v_: -len(adj[v_])):
    if all(v_ in adj[u] for u in clq): clq.append(v_)
    if len(clq) == K: break
for c, v_ in enumerate(clq): add([var(v_, c)])
print('far clique', len(clq), flush=True)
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
seen = set(); t0 = time.time()
for it in range(MAXIT):
    if not sat.solve():
        print('UNSAT after', it, 'rounds; points', n, 'far', len(far), 'radon', len(seen), 'clauses', len(CL), round(time.time() - t0, 1), 's', flush=True)
        json.dump({'a': [an, ad], 'T': str(T), 'points': [[str(x) for x in p] for p in S], 'clauses': CL}, open(OUT + '_unsat.json', 'w'))
        sys.exit(0)
    model = set(l for l in sat.get_model() if l > 0)
    colr = [min(k for k in range(K) if var(p, k) in model) for p in range(n)]
    added = 0; degen = 0
    for k, l in itertools.combinations(range(K), 2):
        Ik = [p for p in range(n) if colr[p] == k]; Il = [p for p in range(n) if colr[p] == l]
        if not Ik or not Il: continue
        Aeq = np.zeros((6, len(Ik) + len(Il))); Aeq[:4, :len(Ik)] = Sf[Ik].T; Aeq[:4, len(Ik):] = -Sf[Il].T
        Aeq[4, :len(Ik)] = 1; Aeq[5, len(Ik):] = 1
        res = linprog(np.zeros(Aeq.shape[1]), A_eq=Aeq, b_eq=[0, 0, 0, 0, 1, 1], bounds=[(0, None)] * Aeq.shape[1], method='highs-ds')
        if res.status != 0: continue
        sup = [j for j in range(Aeq.shape[1]) if res.x[j] > 1e-12]
        idx = [Ik[j] if j < len(Ik) else Il[j - len(Ik)] for j in sup]
        if len(idx) != 6: degen += 1; continue
        rp = radon_exact(idx)
        if rp is None: degen += 1; continue
        A_, B_ = rp; key = (tuple(sorted(A_)), tuple(sorted(B_)))
        if key in seen: continue
        seen.add(key)
        for k2 in range(K):
            for l2 in range(K):
                if k2 != l2: add([-var(p, k2) for p in A_] + [-var(q, l2) for q in B_])
        added += 1
    if it % 10 == 0 or added == 0:
        print('round', it, 'radon', len(seen), 'added', added, 'degenerate', degen, 'sizes', [colr.count(k) for k in range(K)], round(time.time() - t0, 1), 's', flush=True)
    if added == 0:
        print('SEPARABLE colouring of the seed set (no barrier from this set)', flush=True)
        np.save(OUT + '_col.npy', np.c_[Sf, colr]); sys.exit(0)
print('MAXIT', flush=True)
