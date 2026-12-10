#!/usr/bin/env python3
"""E8 roots (scaled: (+-2,+-2,0^6) perms and (+-1)^8 with an even number of minus signs; norm 8) at inner product
THR (0 = 90 deg class, target chi >= 10 = K + 1, K = 9).  Symmetry used: W(D8) (permutations, even sign changes),
exact Stab(x0)-orbit classification of y: x0 = (1^8): stabiliser S8, canon = sorted y; x0 = (2,2,0^6): canon = sorted
(y1, y2), sorted |y| on the zero block, plus the parity of minus signs there when that block of y has no zero.
Lenses {z : <z,x0> >= THR, <z,y> >= THR} go to bnb_colour.py.  Usage: e8_lens_bnb.py THR K OUT"""
import os as _paths_os
import sys, json, os, subprocess, itertools, numpy as np
THR, K, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
R = set()
for i, j in itertools.combinations(range(8), 2):
    for a in (2, -2):
        for b in (2, -2):
            v = [0] * 8; v[i], v[j] = a, b; R.add(tuple(v))
for sg in itertools.product((1, -1), repeat=8):
    if sum(1 for x in sg if x < 0) % 2 == 0: R.add(sg)
V = np.array(sorted(R), np.int64); G = V @ V.T; s2 = 16 - 2 * THR
def canon(x0, y):
    if all(a == 1 for a in x0): return tuple(sorted(y))
    z = [k for k in range(8) if x0[k] == 0]; nz = [k for k in range(8) if x0[k] != 0]
    key = (tuple(sorted(y[k] * np.sign(x0[k]) for k in nz)), tuple(sorted(abs(y[k]) for k in z)))
    if all(y[k] != 0 for k in z): key += (sum(1 for k in z if y[k] < 0) % 2,)
    return key
idx = {tuple(v): i for i, v in enumerate(V.tolist())}
done = set()
if os.path.exists(out):
    for l in open(out): d = json.loads(l); done.add((d['THR'], tuple(d['x0']), tuple(d['y'])))
for x0 in ((1,) * 8, (2, 2, 0, 0, 0, 0, 0, 0)):
    i0 = idx[x0]; NB = np.flatnonzero(G[i0] == THR); reps = {}
    for j in NB.tolist(): reps.setdefault(canon(x0, V[j].tolist()), j)
    print(json.dumps({'x0': x0, 'deg': len(NB), 'reps': len(reps)}), flush=True)
    for key, j in reps.items():
        if (THR, x0, tuple(V[j].tolist())) in done: continue
        L = np.flatnonzero((G[i0] >= THR) & (G[j] >= THR)); Ll = L.tolist()
        fn = (_paths_os.environ.get('RIEMANN_PATH_2841A72AF4', 'input-2841a72af4-%d-%d-%d')) % (THR, i0, j); np.save(fn, V[L].astype(float))
        p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '250', '40000', 'uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/bnb_colour.py', fn, str(s2), str(K), '%d,%d' % (Ll.index(i0), Ll.index(j)), '36000', (_paths_os.environ.get('RIEMANN_PATH_85270B73F7', 'input-85270b73f7.jsonl')), 'e8_%d_%d_%d' % (THR, i0, j)], capture_output=True, text=True)
        res = next((json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')), {'result': 'ERR', 'err': p.stderr[-200:]}); os.remove(fn)
        with open(out, 'a') as f: f.write(json.dumps({'THR': THR, 'x0': list(x0), 'y': V[j].tolist(), 'lens': len(L), 'result': res['result'], 'nodes': res.get('nodes'), 'sec': res.get('sec'), 'err': res.get('err', '')}) + '\n')
        if res['result'] == 'FOUND': print('FOUND'); sys.exit()
