"""bb_block.py - PILOT branch-and-bound: can ANY admissible crux set (r = 1/3) block every fan of a FIXED finite family of central
simplex fans at threshold T?  (open3b)
Blocking needs, for each fan m, a pair x_m, y_m in one closed cell k_m with |x_m - y_m| >= T, all points (and contacts) pairwise <= 1,
inside Omega_3.  Convex except |x_m - y_m| >= T; branch on (cell, direction cap of x_m - y_m); LP relaxation (HiGHS) with lazy
outer-approximation cuts.  INFEASIBLE for all branches => the family is unblockable: every admissible X (finite or compact) has a fan
of the family whose cells have X-diameter < T (floating-point pilot; a real certificate needs exact LP verification).
Usage: bb_block.py M T LEVEL SEED [MAXNODES]"""
import sys, time, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import linprog
M, T, LEV, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); MAXN = int(sys.argv[5]) if len(sys.argv) > 5 else 200000
rng = np.random.default_rng(seed); t0 = time.time(); R = c3b.R; P = c3b.P
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
fans = []
while len(fans) < M:
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); D = V5 @ Q.T
    if len(set(np.argmax(P @ D.T, 1).tolist())) == 3: fans.append(D)
# direction caps: cubed hypersphere boxes at level LEV, only half (first nonzero coord > 0 not needed: keep all, pair unordered -> restrict <u, e0> >= 0 by symmetry)
def caps(level):
    g = np.linspace(-1, 1, 2 ** level + 1); out = []
    for i in range(4):
        oth = [j for j in range(4) if j != i]
        for sg in (1.0, -1.0):
            for idx in itertools.product(range(2 ** level), repeat=3):
                lo = g[list(idx)]; hi = g[[t + 1 for t in idx]]
                ctr = np.zeros(4); ctr[i] = sg; ctr[oth] = (lo + hi) / 2; ctr /= np.linalg.norm(ctr); r = 0
                for cx in itertools.product((0, 1), repeat=3):
                    cor = np.where(np.array(cx) == 1, hi, lo); U = np.zeros(4); U[i] = sg; U[oth] = cor; U /= np.linalg.norm(U)
                    r = max(r, np.arccos(np.clip(U @ ctr, -1, 1)))
                out.append((ctr, r, i, sg, lo, hi))
    return out
def split_cap(cp):
    ctr, r, i, sg, lo, hi = cp; oth = [j for j in range(4) if j != i]; mid = (lo + hi) / 2; out = []
    for cx in itertools.product((0, 1), repeat=3):
        l2 = np.where(np.array(cx) == 1, mid, lo); h2 = np.where(np.array(cx) == 1, hi, mid)
        c = np.zeros(4); c[i] = sg; c[oth] = (l2 + h2) / 2; c /= np.linalg.norm(c); rr = 0
        for cy in itertools.product((0, 1), repeat=3):
            cor = np.where(np.array(cy) == 1, h2, l2); U = np.zeros(4); U[i] = sg; U[oth] = cor; U /= np.linalg.norm(U)
            rr = max(rr, np.arccos(np.clip(U @ c, -1, 1)))
        out.append((c, rr, i, sg, l2, h2))
    return out
CAPS = [cp for cp in caps(LEV) if cp[0][0] > -np.sin(cp[1]) - 1e-12]   # unordered pair: keep caps meeting {u0 >= 0}
def basis_perp(c):
    Bm = np.linalg.svd(np.eye(4) - np.outer(c, c))[0][:, :3]; return Bm.T
NET = np.vstack([np.eye(4), -np.eye(4), np.array(list(itertools.product((0.5, -0.5), repeat=4)))])
class LPState:
    def __init__(self): self.rows = []; self.rhs = []
def solve(assign, maxcut=60):
    """assign: list of (m, k, cap) ; variables: for each assigned fan two points (8 vars).  returns (status, z)"""
    n = len(assign); nv = 8 * n; rows = []; rhs = []
    def add(row, b): rows.append(row); rhs.append(b)
    for a, (m, k, cp) in enumerate(assign):
        D = fans[m]
        for p in (0, 1):
            for j in range(5):
                if j == k: continue
                r = np.zeros(nv); r[8 * a + 4 * p: 8 * a + 4 * p + 4] = -(D[k] - D[j]); add(r, 0.0)
            for d in NET:
                r = np.zeros(nv); r[8 * a + 4 * p: 8 * a + 4 * p + 4] = d / np.linalg.norm(d); add(r, R)
        c, rho = cp[0], cp[1]
        r = np.zeros(nv); r[8 * a: 8 * a + 4] = -c; r[8 * a + 4: 8 * a + 8] = c; add(r, -T * np.cos(min(rho, np.pi / 2 - 1e-6)))
        for e in basis_perp(c):
            for s in (1, -1):
                r = np.zeros(nv); r[8 * a: 8 * a + 4] = s * e - np.tan(min(rho, 1.5)) * c; r[8 * a + 4: 8 * a + 8] = -(s * e - np.tan(min(rho, 1.5)) * c); add(r, 0.0)
    bounds = [(-R, R)] * nv
    for it in range(maxcut):
        res = linprog(np.zeros(nv), A_ub=np.array(rows), b_ub=np.array(rhs), bounds=bounds, method='highs')
        if res.status == 2: return 'infeasible', None
        if res.status != 0: return 'error', None
        z = res.x.reshape(-1, 4); viol = 0
        pts = np.vstack([z, P])
        # ball and contact and pairwise cuts
        for i in range(len(z)):
            nz = np.linalg.norm(z[i])
            if nz > R + 1e-9:
                r = np.zeros(nv); r[4 * i: 4 * i + 4] = z[i] / nz; add(r, R); viol += 1
        Dm = np.sqrt(np.maximum(c3b.dist2(pts), 0))
        for i in range(len(z)):
            for j in range(i + 1, len(pts)):
                if Dm[i, j] > 1 + 1e-9:
                    d = (pts[i] - pts[j]) / Dm[i, j]; r = np.zeros(nv); r[4 * i: 4 * i + 4] = d
                    if j < len(z): r[4 * j: 4 * j + 4] = -d; add(r, 1.0)
                    else: add(r, 1.0 + d @ pts[j])
                    viol += 1
        if viol == 0: return 'feasible', z
    return 'feasible?', z
# per-fan options
opts = []
for m in range(M):
    L = []
    for k in range(5):
        for cp in CAPS:
            st, z = solve([(m, k, cp)], maxcut=30)
            if st != 'infeasible': L.append((m, k, cp))
    opts.append(L)
print('options per fan:', [len(L) for L in opts], f'{time.time()-t0:.1f}s', flush=True)
order = sorted(range(M), key=lambda m: len(opts[m]))
nodes = 0; found = None
def dfs(assign, depth):
    global nodes, found
    if found is not None or nodes > MAXN: return
    if depth == M:
        # leaf: refine until exact or infeasible
        stack = [assign]
        while stack and found is None and nodes <= MAXN:
            a = stack.pop(); nodes += 1
            st, z = solve(a)
            if st == 'infeasible': continue
            gaps = [np.linalg.norm(z[2 * i] - z[2 * i + 1]) for i in range(len(a))]
            worst = int(np.argmin(gaps))
            if gaps[worst] >= T - 1e-9: found = (a, z); return
            m, k, cp = a[worst]
            for ch in split_cap(cp):
                b = list(a); b[worst] = (m, k, ch); stack.append(b)
        return
    m = order[depth]
    for o in opts[m]:
        nodes += 1
        st, z = solve(assign + [o])
        if st != 'infeasible': dfs(assign + [o], depth + 1)
        if found is not None or nodes > MAXN: return
dfs([], 0)
if found is not None:
    a, z = found; print('BLOCKING CONFIGURATION FOUND', len(z), 'points', f'nodes {nodes}', f'{time.time()-t0:.1f}s')
    np.save(f'Borsuk/agents/open3b/out/bbblock_M{M}_T{T}_s{seed}.npy', np.vstack([P, z]))
elif nodes > MAXN: print('BUDGET EXHAUSTED', nodes, f'{time.time()-t0:.1f}s')
else: print('INFEASIBLE: family unblockable (pilot, float)', f'nodes {nodes}', f'{time.time()-t0:.1f}s')

