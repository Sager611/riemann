#!/usr/bin/env python3
"""D2 pipeline with branch and bound: lattice LAT, squared diameters SMIN..SMAX: (1) whole-pool (n+1)-colouring of the
s-graph on L n B(0, sqrt s) (tabu); (2) else, for each point-group representative y of the origin's s-neighbours, the
lens B(0) n B(y) goes to bnb_colour.py with forced edge (0, y).  NONE for all y = no counterexample of diameter sqrt s.
Usage: d2_bnb.py LAT SMIN SMAX OUT TL"""
import os as _paths_os
import sys, json, itertools, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
lat, SMIN, SMAX, out, TL = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
dim = 4 if lat in ('A4', 'A4s') else (8 if lat == 'E8' else int(lat[1:])); K = dim + 1
def member(w):
    if lat[0] == 'Z': return True
    if lat[0] == 'D': return sum(w) % 2 == 0
    if lat == 'E8': return (all(x % 2 == 0 for x in w) or all(x % 2 for x in w)) and sum(w) % 4 == 0
    return True
def rep(w):
    if lat[0] in 'ZD': return tuple(sorted(abs(x) for x in w))
    return min(tuple(sorted(w)), tuple(sorted(-x for x in w)))
import os  # DONE_SKIP: resume, skip thresholds already decided in OUT
done = set()
if os.path.exists(out):
    for l in open(out):
        try:
            r_ = json.loads(l)
            if r_.get('lat') == lat and r_.get('result') in ('COLOURED', 'NONE'): done.add(r_['thr'])
        except Exception: pass
for s in range(SMIN, SMAX + 1):
    if s in done: continue
    R = int(np.floor(np.sqrt(s))); ax = np.arange(-R, R + 1, dtype=np.int16); W = np.zeros((1, 0), np.int16)
    for d_ in range(dim):   # vectorised enumeration with partial-norm pruning
        W = np.hstack([np.repeat(W, len(ax), 0), np.tile(ax, len(W))[:, None]])
        W = W[(W.astype(np.int32) ** 2).sum(1) <= s]
    if lat in ('A4', 'A4s'): W = np.hstack([W, -W.sum(1, keepdims=True)])
    Wi = W.astype(np.int64); ok = (Wi * Wi).sum(1) <= s
    if lat[0] == 'D': ok &= Wi.sum(1) % 2 == 0
    if lat == 'E8': ok &= (np.all(Wi % 2 == 0, axis=1) | np.all(Wi % 2 == 1, axis=1)) & (Wi.sum(1) % 4 == 0)
    P = Wi[ok]; m = len(P); nr = (P * P).sum(1); II, JJ = [], []
    for a in range(0, m, 512):
        Dm = nr[a:a + 512, None] + nr[None, :] - 2 * (P[a:a + 512] @ P.T); i_, j_ = np.nonzero(Dm == s); k_ = j_ > i_ + a; II.append(i_[k_] + a); JJ.append(j_[k_])
    U = np.concatenate(II).astype(np.int32); V = np.concatenate(JJ).astype(np.int32)
    if len(U) == 0: continue
    best = None
    for sd in range(1, 4):
        c, conf = colour_tabu(m, U, V, K, iters=1000000 * sd, seed=sd); best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); break
    if best == 0:
        with open(out, 'a') as f: f.write(json.dumps({'lat': lat, 'thr': s, 'n': m, 'edges': int(len(U)), 'result': 'COLOURED'}) + '\n')
        continue
    reps = {}
    for w in P.tolist():
        if sum(x * x for x in w) == s: reps.setdefault(rep(w), w)
    from bnbpool import run_bnb, py
    jobs = []
    for key, y in sorted(reps.items()):
        ys = ','.join(map(str, y)); fn = (_paths_os.environ.get('RIEMANN_PATH_C6DC84D8F4', 'input-c6dc84d8f4-%s-%d-%s')) % (lat, s, ys.replace(',', '_').replace('-', 'm'))
        o = subprocess.run(py() + ['Borsuk/code/latlens_export.py', lat, str(s), ys, fn], capture_output=True, text=True).stdout.split()
        n_, i0, iy = map(int, o)
        jobs.append({'fn': fn, 's': s, 'K': K, 'F': '%d,%d' % (i0, iy), 'TL': TL, 'tag': '%s_%d_%s' % (lat, s, ys)})
    import os as _os; _os.environ.setdefault('BNB_SYM', {'Z': 'B', 'D': 'B'}.get(lat[0], 'D' if lat == 'E8' else ''))   # orbital branching (bnb_colour.py); '' disables
    res = [r['result'] for r in run_bnb(jobs)]
    with open(out, 'a') as f: f.write(json.dumps({'lat': lat, 'thr': s, 'n': m, 'edges': int(len(U)), 'whole_conf': int(best), 'lenses': len(reps), 'result': 'NONE' if all(x == 'NONE' for x in res) else '/'.join(res)}) + '\n')
