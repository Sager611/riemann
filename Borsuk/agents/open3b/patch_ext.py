r"""patch_ext.py - integral patch-extension tests (open3b, orchestrator review 0413).  For a finite admissible X at r = 1/3, the near-diameter
graph G_T(X) (pairs at distance >= T).  For a patch P (contact zones B(p_k, RHO) ∩ X, RHO = 0 means the contacts only), sample K random
5-colourings of G_T(X \ P) (CaDiCaL with random phases + blocking of the outside assignment) and test each for extension to X (SAT with
the outside colours fixed).  Reports χ-feasibility of G_T(X), patch sizes, and the extension rate.
Usage: patch_ext.py T RHO K files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import c3b
T, RHO, K = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(1)
R = 1 / np.sqrt(3)
def load(f):
    if f.endswith('.txt'): return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts(X):
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < 1e-6)
    for a, b, c in itertools.combinations(S[:400], 3):
        if all(abs(np.linalg.norm(X[i] - X[j]) - 1) < 1e-6 for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < 1e-6:
            return [a, b, c]
    return None
def var(i, c): return int(5 * int(i) + int(c) + 1)
def colouring_solver(n, E, fixed=None, phases=None):
    s = Cadical153()
    for i in range(n):
        s.add_clause([var(i, c) for c in range(5)])
        for c1 in range(5):
            for c2 in range(c1 + 1, 5): s.add_clause([-var(i, c1), -var(i, c2)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    if fixed:
        for i, c in fixed.items(): s.add_clause([var(int(i), int(c))])
    return s
for f in sys.argv[4:]:
    X = load(f); n = len(X); ci = contacts(X)
    if ci is None: print(f'{f}: contacts not found'); continue
    D = np.sqrt(np.maximum(c3b.dist2(X), 0)); E = [(i, j) for i in range(n) for j in range(i + 1, n) if D[i, j] >= T - 1e-12]
    s = colouring_solver(n, E); ok = s.solve(); s.delete()
    dc = np.sqrt(np.maximum(c3b.dist2(X, X[ci]), 0)).min(1)
    P = np.flatnonzero(dc <= RHO + 1e-12) if RHO > 0 else np.array(ci)
    O = np.setdiff1d(np.arange(n), P); idx = {int(o): t for t, o in enumerate(O)}
    EO = [(idx[i], idx[j]) for i, j in E if i in idx and j in idx]
    ext = tried = 0; seen = set()
    so = colouring_solver(len(O), EO)
    for k in range(K):
        so.set_phases([int(v) * (1 if rng.random() < 0.2 else -1) for v in range(1, 5 * len(O) + 1)])
        if not so.solve(): break
        m = so.get_model(); col = {int(O[i]): c for i in range(len(O)) for c in range(5) if m[var(i, c) - 1] > 0}
        key = tuple(col[int(o)] for o in O)
        so.add_clause([-var(i, col[int(O[i])]) for i in range(len(O))])            # block this outside colouring
        if key in seen: continue
        seen.add(key); tried += 1
        sx = colouring_solver(n, E, fixed=col); ext += sx.solve(); sx.delete()
    so.delete()
    print(f'{f.split("/")[-1]:28s} n {n:4d} T {T}: |E(G_T)| {len(E):6d}, 5-colourable {ok}; patch (RHO {RHO}) {len(P)} pts, outside {len(O)}; '
          f'outside colourings tested {tried}, extend {ext} ({ext / max(tried, 1):.3f})', flush=True)
