#!/usr/bin/env python3
"""Diameter flow on S^{n-1} (new node D14): N points with centroid 0 and pairwise angle >= delta; the diameter
(maximal angle) is minimised by sequential LP on tangent moves.  Critical configurations lock many diametral pairs
(anti-self-polar cores, cf. Lovasz's strongly self-dual polytopes, Katz's pointwise extremal sets).  The diameter
graph (pairs within TOL of the maximal angle) is K-coloured by tabu, then kissat.  A non-K-colourable core with
K = n + 1 is a candidate Borsuk counterexample (exact realisation still to be certified).
Usage: dflow.py n N delta SEED ITERS K [TOL]"""
import os as _paths_os
from shutil import which as _paths_which
import numpy as np, sys, json, time, os, subprocess, tempfile
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
n, N, delta, seed, ITERS, K = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
TOL = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-7
rng = np.random.default_rng(seed); cd = np.cos(delta); t0 = time.time()
def nrm(X): return X / np.linalg.norm(X, axis=1)[:, None]
def recentre(X):
    for _ in range(50):
        X = nrm(X - X.mean(0))
        if np.abs(X.mean(0)).max() < 1e-13: break
    return X
# spread phase: repulsion until min angle >= delta
X = recentre(rng.normal(size=(N, n)))
for it in range(3000):
    G = X @ X.T; np.fill_diagonal(G, -2)
    if G.max() <= cd - 1e-9: break
    D = np.maximum(2 - 2 * G, 1e-9); np.fill_diagonal(D, np.inf)
    F = ((X[:, None, :] - X[None, :, :]) / D[:, :, None] ** 2).sum(1)
    F -= (F * X).sum(1)[:, None] * X
    X = recentre(X + 0.002 * F / max(1e-12, np.abs(F).max()))
G = X @ X.T; np.fill_diagonal(G, -2)
if G.max() > cd: print(json.dumps({'n': n, 'N': N, 'delta': delta, 'seed': seed, 'result': 'SPREAD_FAIL', 'maxcos': float(G.max())})); sys.exit()
def step(X, Dl):
    G = X @ X.T; iu = np.triu_indices(N, 1); g = G[iu]; cmin = g.min()
    L = np.flatnonzero(g <= cmin + 8 * Dl * np.sqrt(n) + 1e-9); S = np.flatnonzero(g >= cd - 8 * Dl * np.sqrt(n) - 1e-9)
    I, J = iu[0], iu[1]; nv = N * n + 1; rows, cols, vals, b = [], [], [], []; r = 0
    for k in L:   # tau - <v_i, x_j> - <x_i, v_j> <= g_ij
        i, j = I[k], J[k]
        rows += [r] * (2 * n + 1); cols += list(range(i * n, i * n + n)) + list(range(j * n, j * n + n)) + [N * n]
        vals += list(-X[j]) + list(-X[i]) + [1.0]; b.append(g[k] - 3 * n * Dl * Dl); r += 1
    for k in S:   # <v_i, x_j> + <x_i, v_j> <= cd - g_ij
        i, j = I[k], J[k]
        rows += [r] * (2 * n); cols += list(range(i * n, i * n + n)) + list(range(j * n, j * n + n))
        vals += list(X[j]) + list(X[i]); b.append(cd - g[k] - 3 * n * Dl * Dl); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    er, ec, ev, eb = [], [], [], []; q = 0
    for i in range(N):   # tangent
        er += [q] * n; ec += list(range(i * n, i * n + n)); ev += list(X[i]); eb.append(0.0); q += 1
    sx = X.sum(0)
    for d in range(n):   # centroid
        er += [q] * N; ec += [i * n + d for i in range(N)]; ev += [1.0] * N; eb.append(-sx[d]); q += 1
    Ae = coo_matrix((ev, (er, ec)), shape=(q, nv)).tocsr()
    c = np.zeros(nv); c[-1] = -1
    bnd = [(-Dl, Dl)] * (N * n) + [(None, None)]
    res = linprog(c, A_ub=A, b_ub=np.array(b), A_eq=Ae, b_eq=np.array(eb), bounds=bnd, method='highs')
    if res.status != 0: return None, cmin
    return res.x[:-1].reshape(N, n), cmin
Dl = 0.02; hist = []
for it in range(ITERS):
    V, cmin = step(X, Dl)
    if V is None: Dl /= 2; continue
    Y = recentre(X + V); Gy = Y @ Y.T; iu = np.triu_indices(N, 1); gy = Gy[iu]
    if gy.max() <= cd + 1e-12 and gy.min() >= cmin - 1e-12:
        gain = gy.min() - cmin; X = Y
        if gain < 1e-3 * Dl: Dl /= 2
        else: Dl = min(0.05, Dl * 1.2)
    else: Dl /= 2
    if os.environ.get('DFDBG') and it % 10 == 0: print(it, round(float(np.degrees(np.arccos(cmin))), 6), Dl, None if V is None else float(np.abs(V).max()), file=sys.stderr)
    if Dl < 1e-9: break
G = X @ X.T; iu = np.triu_indices(N, 1); g = G[iu]; cmin = g.min()
E = [(int(i), int(j)) for i, j, x in zip(iu[0], iu[1], g) if x <= cmin + TOL]
deg = np.zeros(N, int)
for i, j in E: deg[i] += 1; deg[j] += 1
core = np.flatnonzero(deg > 0)
out = {'n': n, 'N': N, 'delta': delta, 'seed': seed, 'iters': it + 1, 'Dl': Dl, 'theta': float(np.degrees(np.arccos(cmin))),
       'edges': len(E), 'core': int(len(core)), 'maxdeg': int(deg.max()), 'mindeg_core': int(deg[core].min()) if len(core) else 0,
       'gap': float(np.sort(g)[min(len(g) - 1, len(E))] - cmin), 's': round(time.time() - t0, 1)}
if E:
    U = np.array([e[0] for e in E]); W = np.array([e[1] for e in E])
    col, conf = colour_tabu(N, U, W, k=K, iters=200000, seed=seed)
    out['tabu_conf'] = int(conf)
    c4, conf4 = colour_tabu(N, U, W, k=K - 1, iters=100000, seed=seed); out['tabu_conf_Km1'] = int(conf4)
    if os.environ.get('DFSAVE') and conf4 > 0: np.save((_paths_os.environ.get('RIEMANN_PATH_7C5DA9C16C', 'input-7c5da9c16c-%d-%d-%s-%d')) % (n, N, delta, seed), X)
    if conf > 0:
        fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
        with open(fn, 'w') as f:
            f.write('p cnf %d %d\n' % (N * K, N + len(E) * K))
            for v in range(N): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0\n')
            for i, j in E:
                for c in range(K): f.write('-%d -%d 0\n' % (i * K + c + 1, j * K + c + 1))
        rc = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True).returncode
        os.remove(fn); out['kissat'] = {10: 'SAT', 20: 'UNSAT'}.get(rc, rc)
        if rc == 20: np.save((_paths_os.environ.get('RIEMANN_PATH_787697A861', 'input-787697a861-%d-%d-%s-%d')) % (n, N, delta, seed), X)
print(json.dumps(out), flush=True)
