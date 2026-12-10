#!/usr/bin/env python3
"""D2 pipeline in R^n: for lattice L and squared diameter s: (1) whole-pool (K = n + 1)-colouring of the s-graph on
L ∩ B(0, sqrt s) (tabu, checked); (2) on failure, lens CEGAR for each point-group representative y of the origin's
s-neighbours (nonobtuse_cegar latlens pool, 0 and y forced).  Groups used (all fix 0 and preserve L): signed
permutations (Z^n, D^n), coordinate permutations and -1 (A4 in Z^5, E8 scaled by 2).  Usage: d2_auto.py LAT SMIN SMAX OUT"""
import os as _paths_os
import sys, json, itertools, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
lat, SMIN, SMAX, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
dim = 4 if lat in ('A4', 'A4s') else (8 if lat == 'E8' else int(lat[1:])); n = dim; K = n + 1
def member(w):
    if lat[0] == 'Z': return True
    if lat[0] == 'D': return sum(w) % 2 == 0
    if lat == 'E8': return (all(x % 2 == 0 for x in w) or all(x % 2 for x in w)) and sum(w) % 4 == 0
    if lat == 'A4s': return len({x % 5 for x in w}) == 1
    return True
def pts(s):
    R = int(np.floor(np.sqrt(s)))
    P = []
    for v in itertools.product(range(-R, R + 1), repeat=dim):
        w = v if lat not in ('A4', 'A4s') else (*v, -sum(v))
        if sum(x * x for x in w) <= s and member(w): P.append(w)
    return np.array(P, np.int64)
def rep(w):
    if lat[0] in 'ZD': return tuple(sorted(abs(x) for x in w))
    return min(tuple(sorted(w)), tuple(sorted(-x for x in w)))
def log(d):
    with open(out, 'a') as f: f.write(json.dumps(d) + '\n')
for s in range(SMIN, SMAX + 1):
    P = pts(s); m = len(P); nr = (P * P).sum(1); II, JJ = [], []
    for a in range(0, m, 512):
        D = nr[a:a + 512, None] + nr[None, :] - 2 * (P[a:a + 512] @ P.T); i_, j_ = np.nonzero(D == s); k_ = j_ > i_ + a; II.append(i_[k_] + a); JJ.append(j_[k_])
    U = np.concatenate(II).astype(np.int32); V = np.concatenate(JJ).astype(np.int32)
    if len(U) == 0: continue
    best = None
    for sd in range(1, 4):
        c, conf = colour_tabu(m, U, V, K, iters=1000000 * sd, seed=sd)
        best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); break
    if best == 0:
        log({'lat': lat, 'thr': s, 'n': m, 'edges': int(len(U)), 'result': 'COLOURED'}); continue
    reps = sorted({rep(w) for w in P if int(np.dot(w, w)) == s})
    res_all = []
    for y in reps:
        pool = 'latlens:%s:%d:%s' % (lat, s, ','.join(map(str, y)))
        r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '260', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', pool, str(K), '4000', '1', '0'], capture_output=True, text=True, timeout=40000)
        lines = [json.loads(l) for l in r.stdout.split('\n') if l.startswith('{')]
        res = next((l for l in lines if 'result' in l), {'result': 'ERR', 'err': r.stderr[-200:]}); res_all.append(res['result'])
        if res['result'] == 'FOUND': log({'lat': lat, 'thr': s, 'y': list(y), 'FOUND': True}); break
    log({'lat': lat, 'thr': s, 'n': m, 'edges': int(len(U)), 'whole_conf': int(best), 'lenses': len(reps), 'result': 'NONE' if all(x == 'NONE' for x in res_all) else '/'.join(res_all)})
