#!/usr/bin/env python3
"""Lens split (branch and bound per lens, bnb_colour.py) for a D1 orbit union X = O1 u t*O2 at squared diameter s.  A subset S of X with diameter sqrt(s) and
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
        fn = (_paths_os.environ.get('RIEMANN_PATH_F6B3E83D3C', 'input-f6b3e83d3c-%d-%d')) % (x0, y); np.save(fn, X[L]); Ll = L.tolist()
        p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '250', '40000', 'uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/bnb_colour.py', fn, repr(s), '5', '%d,%d' % (Ll.index(x0), Ll.index(y)), '36000', (_paths_os.environ.get('RIEMANN_PATH_85270B73F7', 'input-85270b73f7.jsonl')), '%s_%s_%s_%d_%d' % (O1, O2, sys.argv[3], x0, y)], capture_output=True, text=True)
        res = next((json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')), {'result': 'ERR'})
        res['iters'] = res.get('nodes'); os.remove(fn)
        with open(out, 'a') as f: f.write(json.dumps({'O1': O1, 'O2': O2, 't': sys.argv[3], 's': s, 'x0': int(x0), 'y': int(y), 'lens': int(len(L)), 'result': res['result'], 'iters': res.get('iters')}) + '\n')
        if res['result'] == 'FOUND': print('FOUND', x0, y); sys.exit()
