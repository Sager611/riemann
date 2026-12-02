#!/usr/bin/env python3
"""Level-2 Lasserre relaxation (O(4)-symmetrised) of: P17 (or a circulant graph) realised as a diameter subgraph in R^d,
x_0 = 0 (translation gauge), Gram entries G_ij = <x_i, x_j> for 1 <= i <= j <= n-1.
Moment variables: y_p = E[G_p], z_{pq} = E[G_p G_q].  PSD blocks (valid for any probability measure on configurations in R^d):
  T  = [[1, y^T], [y, Z]]                                          (degree-2 invariants)
  Y  = [y_ij]                                                      (E[G] >= 0)
  Sym: rows {i<=j}: E[(G_ik G_jl + G_il G_jk)/2 - G_ij G_kl / d]   (traceless symmetric 2-tensors in R^d)
  Alt: rows {i<j}: E[(G_ik G_jl - G_il G_jk)/2]                    (bivectors)
Constraints: edges e(G) = 0 (D_ij = 1) -> E[e] = 0, E[e G_p] = 0; non-edges f = 1 - D_ij >= 0 -> E[f] >= 0, [E[f G_kl]] >= 0,
E[f f'] >= 0 for pairs of non-edges sharing a vertex.  Usage: p17_lasserre.py N S(comma) d SOLVER"""
import sys, json, itertools, time
import numpy as np, cvxpy as cp
t0 = time.time()
N, S, d, SOLVER = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4]
SS = set(S) | {N - s for s in S}
adj = lambda a, b: a != b and ((b - a) % N) in SS
n = N - 1                                   # vectors x_1..x_{N-1}, vertex 0 at the origin
P = [(i, j) for i in range(1, N) for j in range(i, N)]; pid = {p: k for k, p in enumerate(P)}
def gp(i, j): return pid[(min(i, j), max(i, j))]
m = len(P)
Z = cp.Variable((m, m), symmetric=True); y = cp.Variable(m)
def Ey(i, j): return y[gp(i, j)]
def Ez(i, j, k, l): return Z[gp(i, j), gp(k, l)]
cons = []
T = cp.bmat([[np.ones((1, 1)), cp.reshape(y, (1, m))], [cp.reshape(y, (m, 1)), Z]])
cons.append(T >> 0)
Ym = cp.bmat([[Ey(i, j) for j in range(1, N)] for i in range(1, N)]); cons.append(Ym >> 0)
symrows = [(i, j) for i in range(1, N) for j in range(i, N)]
Sym = cp.bmat([[ (Ez(i, k, j, l) + Ez(i, l, j, k)) / 2 - Ez(i, j, k, l) / d for (k, l) in symrows] for (i, j) in symrows])
cons.append(Sym >> 0)
altrows = [(i, j) for i in range(1, N) for j in range(i + 1, N)]
Alt = cp.bmat([[ (Ez(i, k, j, l) - Ez(i, l, j, k)) / 2 for (k, l) in altrows] for (i, j) in altrows])
cons.append(Alt >> 0)
# distance expression D_ij as linear form in G: returns list of (coef, (a,b))
def Dform(i, j):
    if i == 0: return [(1.0, (j, j))]
    if j == 0: return [(1.0, (i, i))]
    return [(1.0, (i, i)), (1.0, (j, j)), (-2.0, (i, j))]
def E_lin(form): return sum(c * Ey(a, b) for c, (a, b) in form)
def E_linG(form, p): return sum(c * Z[gp(a, b), p] for c, (a, b) in form)
nonedges = []
for i in range(N):
    for j in range(i + 1, N):
        form = Dform(i, j)
        if adj(i, j):
            cons.append(E_lin(form) == 1)
            for p in range(m): cons.append(E_linG(form, p) == y[p])          # E[(D - 1) G_p] = 0
        else:
            nonedges.append((i, j, form))
            cons.append(E_lin(form) <= 1)
for (i, j, form) in nonedges:
    # localising: E[(1 - D) G] >= 0 (n x n)
    L = cp.bmat([[Ey(a, b) - E_linG(form, gp(a, b)) for b in range(1, N)] for a in range(1, N)])
    cons.append(L >> 0)
prob = cp.Problem(cp.Minimize(0), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1), 'pairs': m, 'nonedges': len(nonedges)}), flush=True)
try:
    prob.solve(solver=SOLVER, verbose=False)
except Exception as ex:
    print(json.dumps({'error': str(ex)[:300]})); sys.exit(1)
print(json.dumps({'status': prob.status, 'sec': round(time.time() - t0, 1)}))
