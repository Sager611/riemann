#!/usr/bin/env python3
"""Recursive lens search.  Pool = points V (npy), squared diameter s, an edge (x0, y) that a (K+1)-critical subset S of
diameter sqrt(s) is assumed to contain.  S lies in the lens L = B(x0) n B(y) (radius sqrt s); x0 has >= K - 1 further
neighbours in S; branch on the smallest ones z1 < z2 < ... (index order): S lies in L n B(z1) n ... and avoids the other
neighbours of x0 below the last chosen one.  Each node runs nonobtuse_cegar (file pool) with MAXIT; NONE closes the node.
Result NONE = no counterexample through (x0, y).  Usage: lens_rec.py FILE s x0 y K MAXIT DEPTH OUT TAG"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, os, subprocess, numpy as np, time
fn, s, x0, y, K, MAXIT, DEPTH, out, tag = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], int(sys.argv[7]), sys.argv[8], sys.argv[9]
V = np.load(fn).astype(float); nr = (V * V).sum(1); t0 = time.time()
def drow(i): return nr[i] + nr - 2 * V @ V[i]
dx, dy = drow(x0), drow(y)
L = np.flatnonzero((dx <= s + 1e-7) & (dy <= s + 1e-7))
N0 = [int(j) for j in L if abs(dx[j] - s) < 1e-7 and j != y]
stats = {'nodes': 0, 'NONE': 0, 'open': 0}
def cegar(P):
    f2 = (_paths_os.path.join(_paths_tmp(), 'lensrec_%s_%d.npy')) % (tag, os.getpid()); np.save(f2, V[P]); stats['nodes'] += 1
    p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '220', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', 'file:%s:%r' % (f2, s), str(K), MAXIT, '1', '0'], capture_output=True, text=True)
    (os.path.exists(f2) and os.remove(f2))
    l2 = [json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')]
    return next((l for l in l2 if 'result' in l), {'result': 'ERR'})['result']
def sub(chosen):
    P = set(L.tolist())
    for z in chosen: dz = drow(z); P = {j for j in P if dz[j] <= s + 1e-7}
    if chosen: P -= {j for j in N0 if j < chosen[-1] and j not in chosen}
    P = np.array(sorted(P))
    r_ = cegar(P) if (len(P) <= int(os.environ.get('BIG', '1400')) or not chosen) else 'SKIP'
    if r_ == 'NONE': stats['NONE'] += 1; return 'NONE'
    if r_ == 'FOUND': return 'FOUND'
    if len(chosen) >= DEPTH: stats['open'] += 1; return 'OPEN'
    last = chosen[-1] if chosen else -1; Ps = set(P.tolist()); res = []
    for z in N0:
        if z > last and z in Ps:
            q = sub(chosen + [z]); res.append(q)
            if q == 'FOUND': return 'FOUND'
    return 'NONE' if all(x == 'NONE' for x in res) else 'OPEN'
res = sub([])
with open(out, 'a') as f: f.write(json.dumps({'tag': tag, 's': s, 'x0': x0, 'y': y, 'lens': int(len(L)), 'N0': len(N0), 'result': res, 'nodes': stats['nodes'], 'open_leaves': stats['open'], 'sec': round(time.time() - t0, 1)}) + '\n')
print(res, stats)
