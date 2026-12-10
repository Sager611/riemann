#!/usr/bin/env python3
"""D16: octagonal quasicrystal pools in R^4.  Q = {x = a + b*sqrt2 : a, b in Z^4, |x| <= R, |x*| <= Rs}, x* = a - b*sqrt2.
B4 (signed permutations) acts on Q.  Exact squared distances p + q*sqrt2 with p = |da|^2 + 2|db|^2, q = 2 da.db.
MODE pool: every squared distance with maximum degree >= 5: whole-pool 5-colouring (tabu, then kissat 300 s); hard
thresholds are appended to OUT with 'whole_conf' > 0.  MODE lens p q: B4-reduced lenses (x0 over B4-orbit
representatives, y over Stab(x0)-orbit representatives, exact canonical forms) with bnb_colour.py.
Usage: oct_pool.py R Rs pool OUT  |  oct_pool.py R Rs lens OUT p q"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, os, subprocess, tempfile, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
R, Rs, mode, out = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
S2 = np.sqrt(2.0); A = int((R + Rs) / 2) + 1; B = int((R + Rs) / (2 * S2)) + 1
ga = np.array(list(itertools.product(range(-A, A + 1), repeat=4)), np.int64); gb = np.array(list(itertools.product(range(-B, B + 1), repeat=4)), np.int64)
P = []
for b in gb:
    X = ga + b * S2; Xs = ga - b * S2; ok = ((X * X).sum(1) <= R * R + 1e-9) & ((Xs * Xs).sum(1) <= Rs * Rs + 1e-9)
    for a in ga[ok]: P.append(np.concatenate([a, b]))
P = np.array(P, np.int64); Aa, Bb = P[:, :4], P[:, 4:]; X = Aa + Bb * S2; n = len(X)
def pq(i, J):
    dA = Aa[J] - Aa[i]; dB = Bb[J] - Bb[i]; return (dA * dA + 2 * dB * dB).sum(1), (2 * dA * dB).sum(1)
def colour_or_kissat(U, V, K=5):
    best = None
    for sd in (1, 2, 3):
        c, conf = colour_tabu(n, U, V, K, iters=500000 * sd, seed=sd); best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); return 0
    fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d' % (n * K, n + len(U) * K) + chr(10))
        for v in range(n): f.write(' '.join(str(v * K + q + 1) for q in range(K)) + ' 0' + chr(10))
        for a, b in zip(U.tolist(), V.tolist()):
            for q in range(K): f.write('-%d -%d 0' % (a * K + q + 1, b * K + q + 1) + chr(10))
    r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '200', '300', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True); os.remove(fn)
    if r.returncode == 10:
        col = np.full(n, -1)
        for L in (int(x) for l in r.stdout.split(chr(10)) if l.startswith('v') for x in l.split()[1:]):
            if L > 0: col[(L - 1) // K] = (L - 1) % K
        assert (col >= 0).all() and not np.any(col[U] == col[V]); return 0
    return best
if mode == 'pool':
    print(json.dumps({'R': R, 'Rs': Rs, 'points': n}), flush=True)
    if os.path.exists(out) and any(json.loads(l).get('R') == R and json.loads(l).get('Rs') == Rs and json.loads(l).get('window_done') for l in open(out) if l.startswith('{')): print('window done'); sys.exit()   # DONE_SKIP
    iu, ju = np.triu_indices(n, 1); PP = np.empty(len(iu), np.int64); QQ = np.empty(len(iu), np.int64)
    for c0 in range(0, len(iu), 2000000):
        I_, J_ = iu[c0:c0 + 2000000], ju[c0:c0 + 2000000]; dA = Aa[J_] - Aa[I_]; dB = Bb[J_] - Bb[I_]
        PP[c0:c0 + len(I_)] = (dA * dA + 2 * dB * dB).sum(1); QQ[c0:c0 + len(I_)] = (2 * dA * dB).sum(1)
    key = PP * 100000 + QQ; order = np.argsort(key, kind='stable'); ks = key[order]
    for grp in np.split(order, np.flatnonzero(np.diff(ks)) + 1):
        p, q = int(PP[grp[0]]), int(QQ[grp[0]]); U = iu[grp].astype(np.int32); V = ju[grp].astype(np.int32)
        deg = np.bincount(np.concatenate([U, V]), minlength=n)
        if deg.max() < 5: continue
        wc = colour_or_kissat(U, V)
        with open(out, 'a') as f: f.write(json.dumps({'R': R, 'Rs': Rs, 'n': n, 's': [p, q], 'sval': p + q * S2, 'edges': int(len(U)), 'maxdeg': int(deg.max()), 'whole_conf': int(wc)}) + chr(10))
    with open(out, 'a') as f: f.write(json.dumps({'R': R, 'Rs': Rs, 'window_done': True}) + chr(10))
    sys.exit()
p0, q0 = int(sys.argv[5]), int(sys.argv[6]); s = float(p0 + q0 * S2)
def coord(i, k): return (int(Aa[i, k]), int(Bb[i, k]))
def sgn(c): return c if c > (0, 0) else ((-c[0], -c[1]) if c < (0, 0) else c)
def ocanon(i): return tuple(sorted(sgn(coord(i, k)) for k in range(4)))
reps0 = {}
for i in range(n): reps0.setdefault(ocanon(i), i)
jobs = []
for oc, x0 in sorted(reps0.items()):
    pp, qq = pq(x0, np.arange(n)); NB = np.flatnonzero((pp == p0) & (qq == q0))
    if len(NB) == 0: continue
    blocks = {}
    for k in range(4): blocks.setdefault(sgn(coord(x0, k)), []).append(k)
    def canon(y):
        key = []
        for c, ks in sorted(blocks.items()):
            if c == (0, 0): key.append(tuple(sorted(sgn(coord(y, k)) for k in ks)))
            else:
                vals = []
                for k in ks:
                    cy = coord(y, k); vals.append(cy if coord(x0, k) == c else (-cy[0], -cy[1]))
                key.append(tuple(sorted(vals)))
        return tuple(key)
    reps = {}
    for y in NB.tolist(): reps.setdefault(canon(y), y)
    dx = pq(x0, np.arange(n)); dxv = dx[0] + dx[1] * S2
    for key, y in reps.items():
        dy = pq(y, np.arange(n)); dyv = dy[0] + dy[1] * S2
        L = np.flatnonzero((dxv <= s + 1e-7) & (dyv <= s + 1e-7)); Ll = L.tolist()
        f2 = (_paths_os.environ.get('RIEMANN_PATH_8E574A994E', 'input-8e574a994e-%s-%s-%d-%d-%d-%d')) % (R, Rs, p0, q0, x0, y); np.save(f2, X[L])
        jobs.append({'fn': f2, 's': s, 'K': 5, 'F': '%d,%d' % (Ll.index(x0), Ll.index(y)), 'TL': 36000, 'tag': 'oct_%s_%s_%d_%d_%d_%d' % (R, Rs, p0, q0, x0, y)})
from bnbpool import run_bnb
import os as _os; _os.environ.setdefault('BNB_SYM', 'B')   # orbital branching (bnb_colour.py); '' disables
res = [r['result'] for r in run_bnb(jobs)]
rec = {'R': R, 'Rs': Rs, 'n': n, 's': [p0, q0], 'lenses': len(res), 'result': 'NONE' if all(x == 'NONE' for x in res) else '/'.join(sorted(set(res)))}
with open(out, 'a') as f: f.write(json.dumps(rec) + chr(10))
print(json.dumps(rec))
