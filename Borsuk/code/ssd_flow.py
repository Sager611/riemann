#!/usr/bin/env python3
"""Generator of strongly self-dual (anti-self-polar) point sets on S^{n-1}, node D14.
X is ssd-type iff the inradius of conv X equals c(X) = -min <x_i, x_j> (always r_in <= c).  Equivalently the caps of
radius arccos c around X cover the sphere and every antipode -x is a deep hole.  Minimise Phi = c - r_in by sequential
LP on tangent moves (facet distances and pair inner products linearised; facets recomputed every step).  At Phi ~ 0
the diameter graph (pairs within TOL of the minimum) is coloured: Lovasz proved chi >= n for ssd sets in R^n... here
chi >= n + 1 on S^{n-1}; chi >= n + 2 would be a Borsuk counterexample.
Usage: ssd_flow.py n N SEED ITERS K [TOL]"""
import os as _paths_os
from shutil import which as _paths_which
import numpy as np, sys, json, time, os, subprocess, tempfile
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from scipy.sparse import coo_matrix
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
n, N, seed, ITERS, K = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
TOL = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-7
rng = np.random.default_rng(seed); t0 = time.time()
def nrm(X): return X / np.linalg.norm(X, axis=1)[:, None]
X = nrm(rng.normal(size=(N, n)))
def facets(X):
    h = ConvexHull(X); out = []
    for simp, eq in zip(h.simplices, h.equations):
        nv = eq[:n]; d = -eq[n]          # nv . y + eq[n] <= 0 inside; unit normal nv, offset d = distance of hyperplane
        P = X[simp]; f = d * nv
        lam = np.linalg.lstsq(np.vstack([P.T, np.ones(len(simp))]), np.append(f, 1.0), rcond=None)[0]
        out.append((simp, nv, d, lam))
    return out
def phi(X):
    G = X @ X.T; np.fill_diagonal(G, 2); c = -G.min()
    try: F = facets(X)
    except Exception: return None, None, None, None
    r = min(f[2] for f in F); return c - r, c, r, F
Dl = 0.05; ph, c, r, F = phi(X)
for it in range(ITERS):
    G = X @ X.T; iu = np.triu_indices(N, 1); g = G[iu]
    L = np.flatnonzero(g <= -c + 6 * Dl + 1e-9); Fa = [f for f in F if f[2] <= r + 6 * Dl + 1e-9]
    nv_ = N * n + 2; rows, cols, vals, b = [], [], [], []; q = 0
    for k in L:   # -(g + <v_i,x_j> + <x_i,v_j>) <= tc   ->  -<v_i,x_j> - <x_i,v_j> - tc <= g
        i, j = iu[0][k], iu[1][k]
        rows += [q] * (2 * n + 1); cols += list(range(i * n, i * n + n)) + list(range(j * n, j * n + n)) + [N * n]
        vals += list(-X[j]) + list(-X[i]) + [-1.0]; b.append(g[k] - 2 * n * Dl * Dl); q += 1
    for simp, nvec, d, lam in Fa:   # d + sum lam_k <n, v_k> >= tr   ->  -sum lam_k <n, v_k> + tr <= d
        for kk, i in enumerate(simp):
            rows += [q] * n; cols += list(range(i * n, i * n + n)); vals += list(-lam[kk] * nvec)
        rows.append(q); cols.append(N * n + 1); vals.append(1.0); b.append(d - 2 * n * Dl * Dl); q += 1
    A = coo_matrix((vals, (rows, cols)), shape=(q, nv_)).tocsr()
    er, ec, ev = [], [], []
    for i in range(N): er += [i] * n; ec += list(range(i * n, i * n + n)); ev += list(X[i])
    Ae = coo_matrix((ev, (er, ec)), shape=(N, nv_)).tocsr()
    cc = np.zeros(nv_); cc[N * n] = 1.0; cc[N * n + 1] = -1.0     # minimise tc - tr
    res = linprog(cc, A_ub=A, b_ub=np.array(b), A_eq=Ae, b_eq=np.zeros(N), bounds=[(-Dl, Dl)] * (N * n) + [(None, None)] * 2, method='highs')
    if res.status != 0: Dl /= 2
    else:
        Y = nrm(X + res.x[:N * n].reshape(N, n)); ph2, c2, r2, F2 = phi(Y)
        if ph2 is not None and ph2 < ph - 1e-13:
            gain = ph - ph2; X, ph, c, r, F = Y, ph2, c2, r2, F2
            Dl = min(0.1, Dl * 1.3) if gain > 1e-2 * Dl else Dl / 1.5
        else: Dl /= 2
    if os.environ.get('SSDDBG') and it % 20 == 0: print(it, ph, c, r, Dl, file=sys.stderr)
    if Dl < 1e-10 or ph < 1e-12: break
G = X @ X.T; iu = np.triu_indices(N, 1); g = G[iu]; cmin = g.min()
E = [(int(i), int(j)) for i, j, x in zip(iu[0], iu[1], g) if x <= cmin + TOL]
deg = np.zeros(N, int)
for i, j in E: deg[i] += 1; deg[j] += 1
out = {'n': n, 'N': N, 'seed': seed, 'iters': it + 1, 'phi': float(ph), 'c': float(c), 'theta': float(np.degrees(np.arccos(cmin))),
       'edges': len(E), 'mindeg': int(deg.min()), 'maxdeg': int(deg.max()), 'nfacets': len(F), 's': round(time.time() - t0, 1)}
if E:
    U = np.array([e[0] for e in E]); W = np.array([e[1] for e in E])
    for kk in (K - 1, K):
        col, conf = colour_tabu(N, U, W, k=kk, iters=200000, seed=seed); out['tabu_%d' % kk] = int(conf)
    if out['tabu_%d' % K] > 0:
        fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
        with open(fn, 'w') as f:
            f.write('p cnf %d %d\n' % (N * K, N + len(E) * K))
            for v in range(N): f.write(' '.join(str(v * K + cl + 1) for cl in range(K)) + ' 0\n')
            for i, j in E:
                for cl in range(K): f.write('-%d -%d 0\n' % (i * K + cl + 1, j * K + cl + 1))
        rc = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True).returncode
        os.remove(fn); out['kissat'] = {10: 'SAT', 20: 'UNSAT'}.get(rc, rc)
    if out['phi'] < 1e-9: np.save((_paths_os.environ.get('RIEMANN_PATH_05725082DB', 'input-05725082db-%d-%d-%d')) % (n, N, seed), X)
print(json.dumps(out), flush=True)
