"""tilebar.py (agent t4dep): EXACT-capable barrier search for convex 5-tilings of the outer body of a regular four-contact configuration.
Claim tested: every tiling of Omega_4 = B(0,sqrt r) cap_i B(q_i,1) cap {z <= 1/2} by 5 closed convex cells has a cell with two points at
distance >= T.  Certificate (if UNSAT): finite exact rational S in Omega_4, far-pair clauses (|p-q|^2 >= T^2) and Radon clauses
(6 points in general position whose unique Radon partition (A,B) has A in one cell and B in another cell is impossible: the separating
hyperplane of the two cells would contain all 6 points).  CEGAR: SAT colouring -> LP hull-intersection test per colour pair -> exact
Radon partition of a basic solution -> clause.  Usage: tilebar.py a_num a_den T NPTS SEED MAXIT OUT.json"""
import sys, json, time, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
from pysat.solvers import Cadical153
an, ad = int(sys.argv[1]), int(sys.argv[2]); T = Fr(sys.argv[3]); NP = int(sys.argv[4]); seed = int(sys.argv[5]); MAXIT = int(sys.argv[6]); OUT = sys.argv[7]
a = Fr(an, ad); r = 3 * a * a; ZT = Fr(1, 2)
SG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
Q = [tuple(a * s for s in sg) + (Fr(0),) for sg in SG]
Qf = np.array([[float(x) for x in q] for q in Q]); rf = float(r); Rf = rf ** 0.5
rng = np.random.default_rng(seed)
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
pool = boundary(8000); Tf = float(T)
deg = np.zeros(len(pool))
for i0 in range(0, len(pool), 200): deg[i0:i0 + 200] = (((pool[i0:i0 + 200, None, :] - pool[None]) ** 2).sum(2) >= Tf * Tf).sum(1)
cand = pool[np.argsort(-deg)[:NP * 3]]; cand = cand[rng.choice(len(cand), NP, replace=False)]
S = list(Q)
for x in cand:
    for shrink in (1e-7, 1e-6, 1e-5):
        p = tuple(Fr(int(round(v * (1 - shrink) * 2 ** 30)), 2 ** 30) for v in x)
        if in_omega_exact(p): S.append(p); break
n = len(S); Sf = np.array([[float(x) for x in p] for p in S])
far = [(i, j) for i in range(n) for j in range(i + 1, n) if sum((x - y) ** 2 for x, y in zip(S[i], S[j])) >= T * T]
print('points', n, 'far pairs', len(far), 'r', float(r), flush=True)
K = 5
def var(p, k): return p * K + k + 1
sat = Cadical153(); clauses = []
def add(cl): sat.add_clause(cl); clauses.append(cl)
for p in range(n): add([var(p, k) for k in range(K)])
for (i, j) in far:
    for k in range(K): add([-var(i, k), -var(j, k)])
# symmetry breaking: greedy far clique gets colours 0, 1, ...
adj = {i: set() for i in range(n)}
for (i, j) in far: adj[i].add(j); adj[j].add(i)
clq = []
for v in sorted(range(n), key=lambda v: -len(adj[v])):
    if all(v in adj[u] for u in clq): clq.append(v)
    if len(clq) == K: break
for c, v in enumerate(clq): add([var(v, c)])
print('far clique', len(clq), flush=True)
def radon_exact(idx):
    """exact affine dependence of 6 points; returns (A, B) index lists if general position (all coefficients nonzero), else None"""
    M = [[S[i][t] for i in idx] for t in range(4)] + [[Fr(1)] * 6]
    # nullspace of 5x6 rational matrix by Gaussian elimination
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
    Apos = [idx[t] for t in range(6) if lam[t] > 0]; Bneg = [idx[t] for t in range(6) if lam[t] < 0]
    return Apos, Bneg
radon_seen = set(); it = 0; t0 = time.time()
while it < MAXIT:
    it += 1
    if not sat.solve():
        print('UNSAT after', it, 'iterations,', len(clauses), 'clauses,', round(time.time() - t0, 1), 's', flush=True)
        json.dump({'a': [an, ad], 'T': str(T), 'points': [[str(x) for x in p] for p in S], 'clauses': clauses, 'result': 'UNSAT'}, open(OUT, 'w'))
        sys.exit(0)
    model = set(l for l in sat.get_model() if l > 0)
    col = [min(k for k in range(K) if var(p, k) in model) for p in range(n)]
    added = 0
    for k, l in itertools.combinations(range(K), 2):
        Ik = [p for p in range(n) if col[p] == k]; Il = [p for p in range(n) if col[p] == l]
        if not Ik or not Il: continue
        # LP: sum lam_p x_p - sum mu_q x_q = 0, sum lam = 1, sum mu = 1, lam, mu >= 0
        Aeq = np.zeros((6, len(Ik) + len(Il))); Aeq[:4, :len(Ik)] = Sf[Ik].T; Aeq[:4, len(Ik):] = -Sf[Il].T; Aeq[4, :len(Ik)] = 1; Aeq[5, len(Ik):] = 1
        res = linprog(np.zeros(Aeq.shape[1]), A_eq=Aeq, b_eq=[0, 0, 0, 0, 1, 1], bounds=[(0, None)] * Aeq.shape[1], method='highs-ds')
        if res.status != 0: continue
        sup = [j for j in range(Aeq.shape[1]) if res.x[j] > 1e-12]
        idx = [Ik[j] if j < len(Ik) else Il[j - len(Ik)] for j in sup]
        if len(idx) != 6: print('  degenerate support', len(idx), flush=True); continue
        rp = radon_exact(idx)
        if rp is None: print('  not in general position', flush=True); continue
        A_, B_ = rp
        key = (tuple(sorted(A_)), tuple(sorted(B_)))
        if key in radon_seen: continue
        radon_seen.add(key)
        for k2 in range(K):
            for l2 in range(K):
                if k2 != l2: add([-var(p, k2) for p in A_] + [-var(q, l2) for q in B_])
        added += 1
    if it % 20 == 0 or added == 0: print('it', it, 'radon', len(radon_seen), 'added', added, 'clauses', len(clauses), round(time.time() - t0, 1), 's', flush=True)
    if added == 0:
        print('SEPARABLE colouring found (no barrier on this S)', flush=True)
        np.save(OUT.replace('.json', '_col.npy'), np.c_[Sf, col]); sys.exit(0)
print('MAXIT reached', flush=True)
