"""powblock3.py — pool + SAT search for a finite admissible K blocking every power diagram of its five contacts (agent low5).
NUMERICAL search (exact certification of a found K would follow separately).
Loop: samples S of weight vectors; pool of candidate unit pairs (sub-pairs of far pairs of cells of sampled w); SAT (CaDiCaL):
choose pairwise compatible pairs (all cross distances <= 1 - TOL) blocking every sample; MILP (HiGHS) on the chosen K finds an
unblocked w with margin t* (or none: BLOCKED); add it to S. UNSAT = no blocking set inside the pool for S (pool then grows).
Usage: powblock3.py CONF.json OUT.json [maxit=60] [seed=1]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import power_cells
from fd import cells_diam2
from scipy.optimize import milp, LinearConstraint, Bounds
from pysat.solvers import Cadical153
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; R = np.sqrt(r)
OUT = sys.argv[2]; MAXIT = int(sys.argv[3]) if len(sys.argv) > 3 else 60; rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
W = 2 * R + 0.2; M = 2 * W + 2 * R + 2; TOL = 1e-7
def scores(X, w): return ((X[:, None, :] - P[None]) ** 2).sum(2) - w[None, :]
def blocks(pairs, w):
    """bool array: pair k (x, y) in a common closed cell of w."""
    X = np.array([p[0] for p in pairs]); Y = np.array([p[1] for p in pairs])
    sx = scores(X, w); sy = scores(Y, w)
    inx = sx <= sx.min(1, keepdims=True) + 1e-12; iny = sy <= sy.min(1, keepdims=True) + 1e-12
    return (inx & iny).any(1)
def gen_candidates(w, seedk):
    wd, xp, xm = cells_diam2(P, r - TOL, power_cells(P, w), None, nstart=10, iters=25, seed=seedk)
    out = []
    for a in range(5):
        if wd[a] <= 1 + 1e-6: continue
        x, y = xp[a], xm[a]; v = (y - x) / np.linalg.norm(y - x); D = wd[a]
        for s in np.linspace(0.15, 0.85, 3) * (D - 1):
            x1 = x + s * v; out.append((x1, x1 + v))
    return out
def solve_milp(K, U):
    n = len(K); nv = 5 + 5 * n; rows, lo, hi = [], [], []
    for xi, x in enumerate(K):
        s = ((x - P) ** 2).sum(1); A = s[:, None] - s[None, :]
        row = np.zeros(nv); row[5 + 5 * xi: 10 + 5 * xi] = 1; rows.append(row); lo.append(1); hi.append(1)
        for a in range(5):
            for b in range(5):
                if a == b: continue
                row = np.zeros(nv)
                if a: row[a - 1] += 1
                if b: row[b - 1] -= 1
                row[4] = -1; row[5 + 5 * xi + a] = -M; rows.append(row); lo.append(A[a, b] - M); hi.append(np.inf)
    for (i, j) in U:
        for a in range(5):
            row = np.zeros(nv); row[5 + 5 * i + a] = 1; row[5 + 5 * j + a] = 1; rows.append(row); lo.append(-np.inf); hi.append(1)
    c = np.zeros(nv); c[4] = -1
    res = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.r_[np.zeros(5), np.ones(5 * n)],
               bounds=Bounds(np.r_[-W * np.ones(4), -1, np.zeros(5 * n)], np.r_[W * np.ones(4), 1, np.ones(5 * n)]), options={'time_limit': 900})
    if res.x is None: return None
    return -res.fun, np.r_[0.0, res.x[:4]]
t0 = time.time()
S = [np.r_[0.0, rng.uniform(-W, W, 4)] for _ in range(150)] + [np.zeros(5)]
pool = []; seedk = 1
for w in S:
    pool += gen_candidates(w, seedk); seedk += 1
status = 'MAXIT'; log = []
for it in range(MAXIT):
    # ensure every sample is blocked by some pool pair; else add candidates for it
    Bm = np.array([blocks(pool, w) for w in S])          # (|S|, |pool|)
    for si in np.where(~Bm.any(1))[0]:
        pool += gen_candidates(S[si], seedk); seedk += 1
    Bm = np.array([blocks(pool, w) for w in S])
    unb = np.where(~Bm.any(1))[0]
    X = np.array([p[0] for p in pool]); Y = np.array([p[1] for p in pool])
    def cross(A_, B_): return ((A_[:, None] - B_[None]) ** 2).sum(2)
    C = np.maximum.reduce([cross(X, X), cross(X, Y), cross(Y, X), cross(Y, Y)])
    np.fill_diagonal(C, 0)
    inc = np.argwhere(np.triu(C > 1 - TOL, 1))
    sat = Cadical153()
    for si in range(len(S)):
        lits = [int(k) + 1 for k in np.where(Bm[si])[0]]
        if lits: sat.add_clause(lits)
    for (k, l) in inc: sat.add_clause([-(int(k) + 1), -(int(l) + 1)])
    ok = sat.solve() if len(unb) == 0 else False
    rec = {'it': it, 'samples': len(S), 'pool': len(pool), 'incompat': int(len(inc)), 'unblockable_samples': int(len(unb)), 'sat': bool(ok), 'sec': round(time.time() - t0, 1)}
    if not ok:
        status = 'UNSAT'; print(json.dumps(rec), flush=True); log.append(rec); break
    model = sat.get_model(); chosen = [k for k in range(len(pool)) if model[k] > 0]
    # greedy shrink: drop chosen pairs not needed for coverage
    need = Bm[:, chosen]; keep = []
    cover = np.zeros(len(S), bool)
    for j in np.argsort(-need.sum(0)):
        if (need[:, j] & ~cover).any(): keep.append(chosen[j]); cover |= need[:, j]
    K = [p.copy() for p in P]; U = []
    for k in keep: K += [pool[k][0], pool[k][1]]; U.append((len(K) - 2, len(K) - 1))
    sol = solve_milp(K, U)
    rec.update({'chosen': len(keep), 'tstar': None if sol is None else round(float(sol[0]), 6)})
    print(json.dumps(rec), flush=True); log.append(rec)
    if sol is None: status = 'MILPFAIL'; break
    if sol[0] <= 1e-7:
        status = 'BLOCKED'; json.dump({'status': status, 'r': r, 'P': P.tolist(), 'K': np.array(K).tolist(), 'U': U}, open(OUT, 'w')); break
    S.append(sol[1])
    for _ in range(3): S.append(np.r_[0.0, np.clip(sol[1][1:] + rng.normal(scale=0.05, size=4), -W, W)])
print(json.dumps({'status': status, 'samples': len(S), 'pool': len(pool), 'sec': round(time.time() - t0, 1)}))
if status != 'BLOCKED': json.dump({'status': status, 'log': log}, open(OUT, 'w'))
