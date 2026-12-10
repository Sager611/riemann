#!/usr/bin/env python3
"""Two-orbit unions in R^n (n = 5..8), signed-permutation groups: X = q*O(v1) u p*O(v2) (integer coordinates),
O(v) = B_n orbit (all signs) or D_n orbit (even sign changes).  For every squared distance s whose graph has maximum
degree >= K = n + 1: whole-pool K-colouring (tabu, then kissat 120 s); otherwise lenses with exact Stab(x0) reduction
(x0 = a representative of each orbit; canonical form of y: (norm, sorted signed values on each block of equal x0 entries,
sorted |values| on the zero block, plus the parity of minus signs there for D_n when that block of y has no zero))
go to bnb_colour.py (bnbpool, PAR workers).  NONE = no subset of X with diameter sqrt(s) needs n + 2 parts.
Usage: un_bnb.py KIND v1 v2 p q OUT   (KIND b or d; v1, v2 comma lists of n integers)"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, os, subprocess, tempfile, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
from bnbpool import run_bnb
kind, v1, v2, p, q, out = sys.argv[1], tuple(int(x) for x in sys.argv[2].split(',')), tuple(int(x) for x in sys.argv[3].split(',')), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
n = len(v1); K = n + 1
def orbit(v):
    s = set()
    for pm in set(itertools.permutations(v)):
        for sg in itertools.product((1, -1), repeat=n):
            if kind == 'd' and 0 not in v and sum(1 for g in sg if g < 0) % 2: continue   # D_n orbit; equals the B_n orbit when v has a zero (entries of v are >= 0)
            s.add(tuple(x * g for x, g in zip(pm, sg)))
    return np.array(sorted(s), np.int64)
A = q * orbit(v1); B = p * orbit(v2); X = np.vstack([A, B]); N = len(X); nA = len(A)
G = X @ X.T; nr = np.diag(G); D = nr[:, None] + nr[None, :] - 2 * G
iu = np.triu_indices(N, 1); dv = D[iu]
def colourable(U, V):
    best = None
    for sd in (1, 2):
        c, conf = colour_tabu(N, U, V, K, iters=400000 * sd, seed=sd); best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); return 0
    fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d' % (N * K, N + len(U) * K) + chr(10))
        for v in range(N): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0' + chr(10))
        for a, b in zip(U.tolist(), V.tolist()):
            for c in range(K): f.write('-%d -%d 0' % (a * K + c + 1, b * K + c + 1) + chr(10))
    r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '250', '120', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True); os.remove(fn)
    if r.returncode == 10:
        col = np.full(N, -1)
        for L in (int(x) for l in r.stdout.split(chr(10)) if l.startswith('v') for x in l.split()[1:]):
            if L > 0: col[(L - 1) // K] = (L - 1) % K
        assert (col >= 0).all() and not np.any(col[U] == col[V]); return 0
    return best
def canon(x0, y):
    blocks = {}
    for k, a in enumerate(x0): blocks.setdefault(a, []).append(k)
    key = [int(y @ y)]
    for a, ix in sorted(blocks.items()):
        if a != 0: key.append(tuple(sorted(int(y[k]) for k in ix)))
        else:
            key.append(tuple(sorted(abs(int(y[k])) for k in ix)))
            if kind == 'd' and all(y[k] != 0 for k in ix): key.append(sum(1 for k in ix if y[k] < 0) % 2)
    return tuple(key)
rows = []
done = set()   # DONE_SKIP
if os.path.exists(out):
    for l in open(out):
        try:
            r_ = json.loads(l)
            ok_ = r_['kind'] == 'b' or r_.get('orbit_fix') or (0 not in r_['v1'] and 0 not in r_['v2'])   # rows of kind d with a zero entry before the orbit fix are void
            if ok_ and (r_['kind'], tuple(r_['v1']), tuple(r_['v2']), r_['p'], r_['q']) == (kind, v1, v2, p, q) and r_['result'] in ('COLOURED', 'NONE'): done.add(r_['s'])
        except Exception: pass
for s in sorted(set(dv.tolist()), reverse=True):
    if int(s) in done: continue
    k = dv == s; U = iu[0][k].astype(np.int32); V = iu[1][k].astype(np.int32)
    deg = np.bincount(np.concatenate([U, V]), minlength=N)
    if deg.max() < K: continue
    wc = colourable(U, V)
    rec = {'kind': kind, 'orbit_fix': 1, 'v1': list(v1), 'v2': list(v2), 'p': p, 'q': q, 's': int(s), 'N': N, 'edges': int(len(U)), 'whole_conf': int(wc)}
    if wc == 0: rec['result'] = 'COLOURED'
    else:
        jobs = []
        for x0 in (0, nA):
            nb = np.flatnonzero(D[x0] == s); reps = {}
            for y in nb.tolist(): reps.setdefault(canon(X[x0], X[y]), y)
            for y in reps.values():
                L = np.flatnonzero((D[x0] <= s) & (D[y] <= s)); Ll = L.tolist()
                fn = (_paths_os.environ.get('RIEMANN_PATH_3D9460E021', 'input-3d9460e021-%s-%s-%s-%d-%d-%d-%d-%d')) % (kind, sys.argv[2].replace(',', ''), sys.argv[3].replace(',', ''), p, q, s, x0, y)
                np.save(fn, X[L].astype(float))
                jobs.append({'fn': fn, 's': float(s), 'K': K, 'F': '%d,%d' % (Ll.index(x0), Ll.index(y)), 'TL': 36000, 'tag': os.path.basename(fn)[:-4]})
        import os as _os; _os.environ.setdefault('BNB_SYM', kind.upper())   # orbital branching (bnb_colour.py); '' disables
        res = [r['result'] for r in run_bnb(jobs)]
        rec['lenses'] = len(jobs); rec['result'] = 'NONE' if all(x == 'NONE' for x in res) else '/'.join(sorted(set(res)))
    with open(out, 'a') as f: f.write(json.dumps(rec) + chr(10))
