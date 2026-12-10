#!/usr/bin/env python3
"""Lens split for a D1 orbit union X = O1 u t*O2 at squared diameter s.  A subset S of X with diameter sqrt(s) and
chi >= 6 contains an edge (x0, y) with x0 in O1 or O2; by H4-transitivity on each orbit x0 is A[0] or B[0] (WLOG),
and S lies in the lens {z : |z - x0|^2 <= s, |z - y|^2 <= s}.  Each lens is searched by nonobtuse_cegar (file pool).
Lenses with identical sorted (|z-x0|^2, |z-y|^2) profiles are run once only if ISO=1 (heuristic); default: all.
Usage: d1_union_lens.py O1 O2 t s OUT [MAXIT]"""
import os as _paths_os
import sys, json, os, subprocess, numpy as np
from fractions import Fraction
O1, O2, t, s0, out = sys.argv[1], sys.argv[2], float(Fraction(sys.argv[3])), float(sys.argv[4]), sys.argv[5]
MAXIT = sys.argv[6] if len(sys.argv) > 6 else '4000'
A = np.load((_paths_os.environ.get('RIEMANN_PATH_248014B78E', 'input-248014b78e-%s')) % O1.replace(':', '_')); B = np.load((_paths_os.environ.get('RIEMANN_PATH_248014B78E', 'input-248014b78e-%s')) % O2.replace(':', '_')) * t
X = np.vstack([A, B]); n = len(X); nr = (X * X).sum(1)
def drow(i): return nr[i] + nr - 2 * X @ X[i]
d0 = drow(0); s = float(d0.flat[np.argmin(np.abs(d0 - s0))]) if np.min(np.abs(d0 - s0)) < 1e-5 else s0
done = set()
if os.path.exists(out):
    for l in open(out): d = json.loads(l); done.add((d['O1'], d['O2'], d['t'], round(d['s'], 5), d['x0'], d['y']))
GR = None
if os.environ.get('GROUP') == 'h4':
    # orbit representatives: X is H4-invariant (checked for every group element on every point); lenses (x0, y) and
    # (x0, g y) with g x0 = x0 are congruent, so one y per Stab(x0)-orbit on N(x0) suffices
    GR = np.load((_paths_os.environ.get('RIEMANN_PATH_660F83CFA0', 'input-660f83cfa0.npy')))
    idx = {tuple(np.round(x, 6)): i for i, x in enumerate(X)}
    for g in GR:   # invariance of X under every element (KeyError otherwise)
        for x in np.round(X @ g.T, 6): idx[tuple(x)]
    def perm_of(gs): return np.array([[idx[tuple(x)] for x in np.round(X @ g.T, 6)] for g in gs], np.int32)
for x0 in (0, len(A)):
    dx = drow(x0); nb = np.flatnonzero(np.abs(dx - s) < 1e-7)
    seen = set()
    if GR is not None:
        st = perm_of([g for g in GR if np.abs(g @ X[x0] - X[x0]).max() < 1e-6]); reps = []; cov = set()
        for y in nb.tolist():
            if y in cov: continue
            reps.append(y); cov |= set(st[:, y].tolist())
        print('x0', x0, 'stab', len(st), 'neighbours', len(nb), 'orbit reps', len(reps), flush=True); nb = np.array(reps)
    for y in nb.tolist():
        dy = drow(y); L = np.flatnonzero((dx <= s + 1e-7) & (dy <= s + 1e-7))
        prof = tuple(sorted(zip(np.round(dx[L], 6), np.round(dy[L], 6))))
        if os.environ.get('ISO') and prof in seen: continue
        seen.add(prof)
        key = (O1, O2, sys.argv[3], round(s, 5), int(x0), int(y))
        if key in done: continue
        fn = (_paths_os.environ.get('RIEMANN_PATH_C83CF89579', 'input-c83cf89579-%d-%d')) % (x0, y); np.save(fn, X[L])
        BIG = os.environ.get('SUBLENS') and len(L) > int(os.environ.get('BIGLENS', '1400'))
        p = subprocess.run(['true'], capture_output=True, text=True) if BIG else subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '220', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', 'file:%s:%r' % (fn, s), '5', MAXIT, '1', '0'], capture_output=True, text=True)
        lines = [json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')]
        res = next((l for l in lines if 'result' in l), {'result': 'ERR'})
        if res['result'] in ('ERR', 'MAXIT') and os.environ.get('SUBLENS'):
            # recursive sub-lens split: a 6-critical S through the edge (x0, y) has >= 4 further neighbours of x0;
            # case on its smallest ones z1 < z2 < ... (index order): S lies in L n B(z1) n B(z2) ... and avoids the
            # other neighbours of x0 below the last chosen one.  Depth <= 4.
            N0 = [int(j) for j in L if abs(dx[j] - s) < 1e-7 and j != y]; Lset = set(L.tolist()); stats = []
            def cegar(P):
                fn2 = fn.replace('.npy', '_s%d.npy' % len(stats)); np.save(fn2, X[P])
                p2 = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '220', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', 'file:%s:%r' % (fn2, s), '5', MAXIT, '1', '0'], capture_output=True, text=True)
                l2 = [json.loads(l) for l in p2.stdout.split('\n') if l.startswith('{')]; os.remove(fn2)
                return next((l for l in l2 if 'result' in l), {'result': 'ERR'})['result']
            def sub(chosen):
                last = chosen[-1]; P = set(Lset)
                for z in chosen: dz = drow(z); P = {j for j in P if dz[j] <= s + 1e-7}
                P -= {j for j in N0 if j < last and j not in chosen}
                P = np.array(sorted(P)); r_ = cegar(P); stats.append((len(chosen), len(P), r_))
                if r_ in ('NONE', 'FOUND') or len(chosen) >= 4: return r_
                subr = [sub(chosen + [z]) for z in N0 if z > last and z in set(P.tolist())]
                return 'NONE' if all(x == 'NONE' for x in subr) else ('FOUND' if 'FOUND' in subr else 'OPEN')
            top = [sub([z]) for z in N0]
            res = {'result': 'NONE' if all(x == 'NONE' for x in top) else ('FOUND' if 'FOUND' in top else 'SUB_OPEN'), 'iters': len(stats)}
        os.remove(fn)
        with open(out, 'a') as f: f.write(json.dumps({'O1': O1, 'O2': O2, 't': sys.argv[3], 's': s, 'x0': int(x0), 'y': int(y), 'lens': int(len(L)), 'result': res['result'], 'iters': res.get('iters')}) + '\n')
        if res['result'] == 'FOUND': print('FOUND', x0, y); sys.exit()
