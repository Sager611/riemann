#!/usr/bin/env python3
"""cex4: FORCED-CELL normal conflict graph G_N(X) of a finite crux set X at r = 1/3 (any crux body K ⊇ X has N(x) ⊇ cone W(x),
W(x) = {x̂ if |x| = R} ∪ {x − z : z ∈ X, |x − z| = 1}).  By Prop. N (fitting form), if K splits there are open antipodal-free O_1..O_5
with every N(x) inside one O_k, so x, x' of the same colour need cone W(x) ∩ −cone W(x') = {0}, i.e. 0 ∉ conv(W(x) ∪ W(x')) (Gordan).
Hence: chi(G_N(X)) >= 6  =>  NO crux body containing X splits (a Borsuk counterexample).  Edges by LP (scipy, with a margin report);
chromatic number by SAT (pysat).  Usage: normal_conflict.py SET.npy [TOL]"""
import sys, itertools, numpy as np
from scipy.optimize import linprog
from pysat.solvers import Cadical153
X = np.load(sys.argv[1])[:, :4]; TOL = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-9; n = len(X); R2 = 1 / 3
D2 = ((X[:, None] - X[None]) ** 2).sum(2); nx = (X * X).sum(1)
W = []
for i in range(n):
    w = []
    if abs(nx[i] - R2) < TOL: w.append(X[i] / np.sqrt(nx[i]))
    for j in np.flatnonzero(np.abs(D2[i] - 1) < TOL): w.append(X[i] - X[j])
    W.append(np.array(w) if w else np.zeros((0, 4)))
def conflict(A, B):
    """0 ∈ conv(A ∪ B)?  LP: max s s.t. <h, a> >= s, <h, b> >= s, -1 <= h <= 1; conflict iff optimum s <= 0 (no strict separating h)."""
    M = np.vstack([A, B]);  # variables h (4), s; maximise s
    c = np.zeros(5); c[4] = -1
    A_ub = np.hstack([-M, np.ones((len(M), 1))]); b_ub = np.zeros(len(M))
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(-1, 1)] * 4 + [(None, 1)], method='highs')
    return -res.fun   # optimum s (> 0: separable, no conflict)
E = []; margins = []
for i, j in itertools.combinations(range(n), 2):
    if len(W[i]) == 0 or len(W[j]) == 0: continue
    s = conflict(W[i], W[j]); margins.append(s)
    if s <= 1e-9: E.append((i, j))
selfc = [i for i in range(n) if len(W[i]) and conflict(W[i], W[i][:0] if False else W[i]) <= 1e-9]
deg = np.zeros(n, int)
for i, j in E: deg[i] += 1; deg[j] += 1
diam = [(i, j) for i, j in itertools.combinations(range(n), 2) if abs(D2[i, j] - 1) < TOL]
print('points %d  forced-cell sizes %s' % (n, [len(w) for w in W]))
print('diameter edges %d   normal-conflict edges %d   self-conflicting cells %s' % (len(diam), len(E), selfc))
pos = sorted(m for m in margins if m > 1e-9); print('smallest positive separation margins: %s' % np.round(pos[:6], 6))
def colourable(k):
    S = Cadical153(); v = lambda i, c: i * k + c + 1
    for i in range(n): S.add_clause([v(i, c) for c in range(k)])
    for i, j in E:
        for c in range(k): S.add_clause([-v(i, c), -v(j, c)])
    for c in range(k): S.add_clause([v(0, c)] if c == 0 else [-v(0, c)])   # symmetry breaking on vertex 0
    ok = S.solve(); m = S.get_model() if ok else None; S.delete(); return ok, m
for k in range(1, 7):
    ok, m = colourable(k)
    if ok:
        col = [next(c for c in range(k) if m[i * k + c] > 0) for i in range(n)]
        print('chi(G_N) = %d   colouring %s' % (k, col)); break
else: print('chi(G_N) >= 7')
