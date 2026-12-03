r"""patch_struct.py - colour-freedom (backbone) analysis for the patch-extension refocus (open3b, review 0413).
For admissible X and threshold T: fix contacts to colours 0,1,2; for every other point x and colour c in {0,1,2,N} (N = a non-contact
colour; 3 and 4 are symmetric) decide SAT of G_T(X) with x -> c.  Prints per-point features (|b|, b-angle, barycentric mu, depth delta,
distance to the nearest contact, which contacts it is T-far from) grouped by feasible-colour pattern.
Usage: patch_struct.py T files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import c3b
T = float(sys.argv[1]); R = 1 / np.sqrt(3)
def load(f):
    if f.endswith('.txt'): return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts(X):
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < 1e-6)
    for a, b, c in itertools.combinations(S[:400], 3):
        if all(abs(np.linalg.norm(X[i] - X[j]) - 1) < 1e-6 for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < 1e-6:
            return [a, b, c]
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[2:]:
    X = load(f); n = len(X); ci = contacts(X); Pc = X[ci]
    # frame: W = span of contacts, Pi = complement
    Wb = np.linalg.qr(Pc[:2].T)[0]; Pb = np.linalg.svd(np.eye(4) - Wb @ Wb.T)[0][:, :2]
    D = np.sqrt(np.maximum(c3b.dist2(X), 0)); E = np.argwhere(np.triu(D >= T - 1e-12, 1))
    s = Cadical153()
    for i in range(n):
        s.add_clause([var(i, c) for c in range(5)])
        for c1, c2 in itertools.combinations(range(5), 2): s.add_clause([-var(i, c1), -var(i, c2)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    for k in range(3): s.add_clause([var(ci[k], k)])
    if not s.solve(): print(f'{f}: G_T not 5-colourable at T = {T}'); continue
    b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    # barycentric mu from W-projection: x_W = sum mu_k p_k, sum mu_k = 1
    A = np.vstack([Pc.T, np.ones(3)]); xw = X @ Wb @ Wb.T
    mu = np.linalg.lstsq(A, np.vstack([xw.T, np.ones(n)]), rcond=None)[0].T
    delta = 1 / 3 - np.sum(X * X, 1); dc = np.sqrt(np.maximum(c3b.dist2(X, Pc), 0))
    pats = {}
    for i in range(n):
        if i in ci: continue
        feas = tuple(c for c in range(4) if s.solve(assumptions=[var(i, c)]))
        pats.setdefault(feas, []).append(i)
    print(f'== {f.split("/")[-1]} n {n} T {T}: |E| {len(E)}; feasible-colour patterns (0,1,2 = contact colours, 3 = non-contact):')
    for feas, idx in sorted(pats.items(), key=lambda t: -len(t[1])):
        idx = np.array(idx)
        far = [''.join(str(k) for k in range(3) if dc[i, k] >= T - 1e-12) or '-' for i in idx]
        print(f'  {str(feas):14s} {len(idx):4d} pts | |b| {bn[idx].min():.3f}-{bn[idx].max():.3f} | nearest-contact dist {dc[idx].min(1).min():.3f}-{dc[idx].min(1).max():.3f} '
              f'| delta max {delta[idx].max():.3f} | T-far-from-contacts {sorted(set(far))}')
    s.delete()
