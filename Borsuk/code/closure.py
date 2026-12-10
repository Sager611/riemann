#!/usr/bin/env python3
"""theta-closure of a spherical set (node D14/D1): repeatedly add every point p of S^{n-1} that lies at angle exactly
theta from three (n - 1 in general) points of X and within theta of all of X; then colour the diameter graph.
Floating point (tolerance 1e-9); a non-(n+1)-colourable outcome must be re-derived exactly before any claim.
Usage: closure.py SEEDFILE.npy MAXN ROUNDS SEED K"""
import os as _paths_os
from shutil import which as _paths_which
import numpy as np, sys, json, os, subprocess, tempfile, itertools, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
MAXN, ROUNDS, seed, K = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); t0 = time.time()
if sys.argv[1].startswith('tri:') or sys.argv[1].startswith('path:'):
    # seed on S^3: tri = three points pairwise at angle theta (theta <= 120); path = a ~ b ~ c with angle(a, c) < theta
    kind, th = sys.argv[1].split(':'); c0 = np.cos(np.radians(float(th))); n = 4
    a = np.array([1.0, 0, 0, 0])
    if kind == 'tri':
        # b, c with <a,b> = <a,c> = <b,c> = c0: b = (c0, s, 0, 0), c = (c0, t, u, 0)
        sb = np.sqrt(1 - c0 * c0); b = np.array([c0, sb, 0, 0]); t_ = (c0 - c0 * c0) / sb; u_ = np.sqrt(1 - c0 * c0 - t_ * t_); cc = np.array([c0, t_, u_, 0])
        X = np.array([a, b, cc])
    else:
        sb = np.sqrt(1 - c0 * c0); b = np.array([c0, sb, 0, 0]); v = rng.normal(size=4); v -= (v @ b) * b; v /= np.linalg.norm(v)
        cc = c0 * b + np.sqrt(1 - c0 * c0) * v
        if a @ cc < c0: cc = c0 * b - np.sqrt(1 - c0 * c0) * v
        X = np.array([a, b, cc])
    # one random extra point inside all caps
    for _ in range(10000):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        if (X @ q).min() > c0 + 0.05: X = np.vstack([X, q]); break
else:
    X = np.load(sys.argv[1]); n = X.shape[1]
# dedupe seed
keep = []
for i in range(len(X)):
    if all(np.linalg.norm(X[i] - X[j]) > 1e-7 for j in keep): keep.append(i)
X = X[keep]; G = X @ X.T; c = G.min()
def cand(X, idx):
    A = X[list(idx)]                      # (n-1) x n ; solve <p, a> = c for all a, |p| = 1
    p0, *_ = np.linalg.lstsq(A, np.full(len(idx), c), rcond=None)
    U, S, Vt = np.linalg.svd(A); 
    if S[-1] < 1e-9: return []
    d = Vt[-1]; d -= A.T @ np.linalg.lstsq(A @ A.T, A @ d, rcond=None)[0]; d /= np.linalg.norm(d)
    p0 = p0 - (p0 @ d) * d; q = 1 - p0 @ p0
    if q < 0: return []
    return [p0 + s * np.sqrt(q) * d for s in (1, -1)]
for rd in range(ROUNDS):
    N = len(X); G = X @ X.T
    adj = [np.flatnonzero(np.abs(G[i] - c) < 1e-9) for i in range(N)]
    trip = set()
    # triples (n-1 tuples) drawn from neighbourhoods and random tuples
    for i in range(N):
        for comb in itertools.combinations(range(N), n - 1):
            pass
        break
    combs = list(itertools.combinations(range(N), n - 1))
    if len(combs) > 20000: combs = [tuple(sorted(rng.choice(N, n - 1, replace=False))) for _ in range(20000)]
    new = []
    for cb in combs:
        for p in cand(X, cb):
            if (X @ p).min() >= c - 1e-9 and all(np.linalg.norm(p - q) > 1e-6 for q in new) and np.linalg.norm(X - p, axis=1).min() > 1e-6:
                new.append(p)
    if not new: break
    rng.shuffle(new); added = []
    for p in new:   # add greedily, keeping pairwise angles <= theta
        if all(p @ q >= c - 1e-9 for q in added): added.append(p)
        if len(X) + len(added) >= MAXN: break
    X = np.vstack([X, np.array(added)])
    if len(X) >= MAXN: break
N = len(X); G = X @ X.T; iu = np.triu_indices(N, 1); g = G[iu]
E = [(int(i), int(j)) for i, j, x in zip(iu[0], iu[1], g) if abs(x - c) < 1e-9]
assert g.min() >= c - 1e-9
deg = np.zeros(N, int)
for i, j in E: deg[i] += 1; deg[j] += 1
out = {'seedfile': os.path.basename(sys.argv[1]), 'theta': float(np.degrees(np.arccos(c))), 'N': N, 'rounds': rd + 1, 'edges': len(E), 'maxdeg': int(deg.max()), 'deg>=K': int((deg >= K).sum())}
U = np.array([e[0] for e in E]); W = np.array([e[1] for e in E])
col, conf = colour_tabu(N, U, W, k=K, iters=500000, seed=seed); out['tabu'] = int(conf)
if conf:
    fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (N * K, N + len(E) * K))
        for v in range(N): f.write(' '.join(str(v * K + cl + 1) for cl in range(K)) + ' 0\n')
        for i, j in E:
            for cl in range(K): f.write('-%d -%d 0\n' % (i * K + cl + 1, j * K + cl + 1))
    rc = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '290', '1800', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True).returncode
    os.remove(fn); out['kissat'] = {10: 'SAT', 20: 'UNSAT'}.get(rc, rc)
    if rc == 20: np.save((_paths_os.environ.get('RIEMANN_PATH_334941B237', 'input-334941b237-%d')) % seed, X)
out['s'] = round(time.time() - t0, 1); print(json.dumps(out), flush=True)
