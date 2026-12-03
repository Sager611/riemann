r"""v2_adv.py - CEGAR adversary against Claim V2 at r = 1/3 (PATCH.md §9): every point gets its W-Voronoi colour or 3 / 4 (SAT).
Move on the current colouring c: a new point w blocking all three of its options: w T-far from a point of colour vor(w) (same part,
kept), from a point of colour 3 and from a point of colour 4 (when those classes are empty, w is only required T-far from the others).
New points in Omega_3 within 1 - m of X (SLSQP, slack maximised).  Stops when V2 is UNSAT.  Usage: v2_adv.py T ITERS SEED [START]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
import c3b
T, ITERS, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); START = sys.argv[4] if len(sys.argv) > 4 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T; MG = 1e-5
OUT = f'Borsuk/agents/open3b/out/v2adv_T{T}_s{SEED}.npy'
def vor(Y): v = np.argmin(((Y[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); v[:3] = [0, 1, 2]; return v
def solve_v2(X):
    n = len(X); v = vor(X); D2 = ((X[:, None] - X[None]) ** 2).sum(-1); I, J = np.nonzero(np.triu(D2 >= T2 - 1e-12, 1))
    s = Cadical153(); c = lambda x: int(x) + 1; z = lambda x: int(x) + 1 + n
    for x, y in zip(I, J):
        if v[x] == v[y]: s.add_clause([c(x), c(y)])
        s.add_clause([-c(x), -c(y), z(x), z(y)]); s.add_clause([-c(x), -c(y), -z(x), -z(y)])
    # prefer few recoloured points: try to keep contacts Voronoi (not required)
    ok = s.solve()
    if not ok: s.delete(); return None
    m = set(t for t in s.get_model() if t > 0); s.delete()
    col = v.copy()
    for x in range(n):
        if c(x) in m: col[x] = 4 if z(x) in m else 3
    return col
def cons_pt(w, X, t): return np.r_[R * R - w @ w - t, 1 - ((w[None] - P) ** 2).sum(1) - t, (1 - MG) - ((X[3:] - w) ** 2).sum(1) - t]
X = np.array(P)
if START: X = np.vstack([X, np.load(START)[3:, :4]])
fails = 0; t0 = time.time()
for it in range(ITERS):
    col = solve_v2(X)
    if col is None: print(f'it {it}: V2 UNSAT at n {len(X)}', flush=True); np.save(OUT, X); break
    best = (None, -1)
    for trial in range(10):
        k = int(rng.integers(3)); tg = []
        same = np.flatnonzero((col == k)); c3 = np.flatnonzero(col == 3); c4 = np.flatnonzero(col == 4)
        if len(same): tg.append(X[int(rng.choice(same))])
        if len(c3): tg.append(X[int(rng.choice(c3))])
        if len(c4): tg.append(X[int(rng.choice(c4))])
        def cs(z_, tg=tg, k=k):
            w, t = z_[:4], z_[4]; dW = ((w[:2][None] - P[:, :2]) ** 2).sum(1)
            return np.r_[cons_pt(w, X, t), [dW[l] - dW[k] - t for l in range(3) if l != k], [((w - y) ** 2).sum() - T2 - t for y in tg]]
        ang = rng.uniform(0, 2 * np.pi); w0 = np.r_[P[k][:2] * rng.uniform(0, 0.8), rng.uniform(0.1, 0.5) * np.cos(ang), rng.uniform(0.1, 0.5) * np.sin(ang)]
        r = minimize(lambda z_: -z_[4], np.r_[w0, -0.2], constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        if cs(r.x).min() >= -1e-10 and r.x[4] > best[1]: best = (r.x[:4], r.x[4])
        if best[1] > 1e-4: break
    if best[0] is None or best[1] < 1e-7: fails += 1
    else: X = np.vstack([X, best[0]])
    if it % 10 == 0: print(f'it {it}: n {len(X)}, recoloured {int((col >= 3).sum())}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if fails >= int(__import__('os').environ.get('MAXF', '300')): break
col = solve_v2(X)
print(f'FINAL n {len(X)}: V2 {"UNSAT" if col is None else "SAT"}; diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.6f}', flush=True)
