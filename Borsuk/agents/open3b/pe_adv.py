r"""pe_adv.py - CEGAR adversary against the strict patch extension PE(beta) at r = 1/3 (PATCH.md §8): near points (|b| < beta) keep
their W-Voronoi colour (contacts their index); the patch {|b| >= beta} must be list-coloured (SAT).  Moves on the current colouring c:
 (N) a new near point z (Voronoi part k, |b_z| <= beta - m) T-far from a patch point x with c(x) = k;
 (P) a new patch point w (|b_w| >= beta + m) T-far from one point of each colour class (all five blocked).
All new points in Omega_3 and within 1 - m of every point (SLSQP, slack maximised).  Stops when the extension is UNSAT (saved).
Usage: pe_adv.py T BETA ITERS SEED [START]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
import c3b
T, BETA, ITERS, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
START = sys.argv[5] if len(sys.argv) > 5 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T; MG = 1e-5
OUT = f'Borsuk/agents/open3b/out/peadv_T{T}_b{BETA}_s{SEED}.npy'
def vor(X): return np.argmin(((X[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1)
def colour(X):
    n = len(X); bn = np.linalg.norm(X[:, 2:], axis=1); patch = bn >= BETA; patch[:3] = False
    col = vor(X); col[:3] = [0, 1, 2]
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = D2 >= T2 - 1e-12
    idx = np.flatnonzero(patch); L = {}
    for i in idx:
        bad = set(col[~patch & far[i]].tolist()); L[i] = [c for c in range(5) if c not in bad]
    s = Cadical153(); v = lambda i, c: int(5 * i + c + 1)
    for i in idx: s.add_clause([v(i, c) for c in L[i]] if L[i] else [v(i, 0), -v(i, 0)] and [1, -1])
    for a in range(len(idx)):
        for b_ in range(a + 1, len(idx)):
            i, j = idx[a], idx[b_]
            if far[i, j]:
                for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    if any(len(L[i]) == 0 for i in idx): s.delete(); return None, patch
    ok = s.solve()
    if not ok: s.delete(); return None, patch
    m = set(x for x in s.get_model() if x > 0); s.delete()
    for i in idx: col[i] = [c for c in range(5) if v(i, c) in m][0]
    return col, patch
def base_cons(w, X, t):
    return np.r_[R * R - w @ w - t, 1 - ((w[None] - P) ** 2).sum(1) - t, (1 - MG) - ((X[3:] - w) ** 2).sum(1) - t]
def solve(fun_extra, w0, X):
    cs = [{'type': 'ineq', 'fun': lambda z: np.r_[base_cons(z[:4], X, z[4]), fun_extra(z[:4], z[4])]}]
    r = minimize(lambda z: -z[4], np.r_[w0, -0.2], constraints=cs, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-12})
    ok = cs[0]['fun'](r.x).min() >= -1e-10 and r.x[4] > 1e-7
    return (r.x[:4], r.x[4]) if ok else (None, -1)
X = np.array(P)
if START: X = np.vstack([X, np.load(START)[3:, :4]])
fails = 0; t0 = time.time()
for it in range(ITERS):
    col, patch = colour(X)
    if col is None: print(f'it {it}: PE UNSAT at n {len(X)}', flush=True); np.save(OUT, X); break
    pidx = np.flatnonzero(patch); move = None
    if len(pidx) and rng.random() < 0.6:
        cand = [i for i in pidx if col[i] < 3]
        for i in (rng.choice(cand, size=min(4, len(cand)), replace=False) if cand else []):
            i = int(i); k = int(col[i]); x = X[i]
            def ex(w, t, x=x, k=k):
                dW = ((w[:2][None] - P[:, :2]) ** 2).sum(1)
                return np.r_[((w - x) ** 2).sum() - T2 - t, (BETA - MG) ** 2 - w[2:] @ w[2:] - t, [dW[l] - dW[k] - t for l in range(3) if l != k]]
            best = (None, -1)
            for _ in range(6):
                w0 = np.r_[P[k][:2] * rng.uniform(0.2, 0.9), -x[2:] * rng.uniform(0, 0.6)]
                w, t = solve(ex, w0, X)
                if t > best[1]: best = (w, t)
            move = best[0]
            if move is not None: break
    else:
        tg = []; cls = [c for c in range(5) if (col == c).any()]
        K = min(len(cls), int(rng.integers(1, 6))); pick = rng.choice(cls, size=K, replace=False)
        for c in pick:
            cl = np.flatnonzero(col == c); tg.append(X[int(rng.choice(cl))])
        def ex(w, t, tg=tg): return np.r_[[((w - y) ** 2).sum() - T2 - t for y in tg], w[2:] @ w[2:] - (BETA + MG) ** 2 - t]
        best = (None, -1)
        for _ in range(6):
            w0 = np.r_[rng.normal(scale=0.15, size=2), rng.normal(size=2)]; w0[2:] *= 0.45 / np.linalg.norm(w0[2:])
            w, t = solve(ex, w0, X)
            if t > best[1]: best = (w, t)
        move = best[0]
    if move is None: fails += 1
    else: X = np.vstack([X, move])
    if it % 10 == 0: print(f'it {it}: n {len(X)}, patch {int(patch.sum())}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if fails >= 300: break
col, patch = colour(X)
print(f'FINAL n {len(X)}: patch {int(patch.sum())}; PE {"UNSAT" if col is None else "SAT"}; diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.6f}', flush=True)
