#!/usr/bin/env python3
"""Lens split for big Weyl-orbit pools (a/b/d types) at inner-product threshold THR, target chi >= K + 1.
x0 = first orbit point (the group is transitive); y runs over Stab(x0)-orbit representatives of N(x0) = {y: <x0,y> = THR},
classified exactly: b (all signed permutations): sorted y on each block of equal x0 entries (signs free on zero
entries -> |y| there); d (even sign changes): as b with |y| on zero blocks, plus the parity of negative entries when x0
has no zero entry; a (coordinate permutations in R^(n+1)): sorted y on each block of equal x0 entries.
Each lens {z: <z,x0> >= THR, <z,y> >= THR} goes to nonobtuse_cegar (file pool, squared diameter 2|v|^2 - 2 THR).
Usage: orbit_lens2.py POOL THR K FREE OUT"""
import os as _paths_os
import sys, json, os, subprocess, itertools, numpy as np
pool, THR, K, FREE, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
kind, vs = pool.split(':'); v = tuple(int(x) for x in vs.split(','))
def orbit(v, signs):
    s = set()
    for pm in set(itertools.permutations(v)):
        for sg in itertools.product((1, -1), repeat=len(v)):
            if signs == 'even' and sum(1 for x, g in zip(pm, sg) if x != 0 and g < 0) % 2: continue
            if signs == 'none' and any(g < 0 for g in sg): continue
            s.add(tuple(x * g for x, g in zip(pm, sg)))
    return np.array(sorted(s), np.int64)
V = orbit(v, {'a': 'none', 'b': 'all', 'd': 'even'}[kind[0]]); nn = int(V[0] @ V[0]); x0 = V[0]; s2 = 2 * nn - 2 * THR
blocks = {}
for i, a in enumerate(x0.tolist()): blocks.setdefault(abs(a) if kind[0] in 'bd' else a, []).append(i)
def canon(y):
    key = []
    for a, idx in sorted(blocks.items()):
        if kind[0] in 'bd':
            if a == 0: key.append(tuple(sorted(abs(int(y[i])) for i in idx)))
            else: key.append(tuple(sorted(int(y[i]) * (1 if x0[i] > 0 else -1) for i in idx)))
        else: key.append(tuple(sorted(int(y[i]) for i in idx)))
    if kind[0] == 'd' and 0 not in blocks: key.append(sum(1 for i in range(len(y)) if y[i] * x0[i] < 0) % 2)
    return tuple(key)
NB = [j for j in range(len(V)) if int(V[j] @ x0) == THR]
reps = {}
for j in NB: reps.setdefault(canon(V[j]), j)
done = set()
if os.path.exists(out):
    for l in open(out):
        d = json.loads(l); done.add((d['pool'], d['THR'], d['y']))
print(json.dumps({'pool': pool, 'THR': THR, 'orbit': len(V), 'deg': len(NB), 'reps': len(reps)}), flush=True)
for key, j in reps.items():
    if (pool, THR, j) in done: continue
    y = V[j]; L = np.flatnonzero(((V @ x0) >= THR) & ((V @ y) >= THR))
    fn = (_paths_os.environ.get('RIEMANN_PATH_4427412DCF', 'input-4427412dcf-%s-%d-%d')) % (kind, THR, j); np.save(fn, V[L].astype(float))
    Ll = L.tolist()
    if os.environ.get('BNB'):
        p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '250', '40000', 'uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/bnb_colour.py', fn, str(s2), str(K), '%d,%d' % (Ll.index(0), Ll.index(j)), '36000', (_paths_os.environ.get('RIEMANN_PATH_85270B73F7', 'input-85270b73f7.jsonl')), '%s_%d_%d' % (pool, THR, j)], capture_output=True, text=True)
    else:
        p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '220', '30000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', 'file:%s:%d' % (fn, s2), str(K), '4000', '1', FREE], capture_output=True, text=True)
    lines = [json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')]
    res = next((l for l in lines if 'result' in l), {'result': 'ERR', 'err': p.stderr[-200:]}); os.remove(fn)
    if 'nodes' in res: res['iters'] = res['nodes']
    with open(out, 'a') as f: f.write(json.dumps({'pool': pool, 'THR': THR, 'y': int(j), 'lens': int(len(L)), 'result': res['result'], 'iters': res.get('iters'), 'err': res.get('err', '')[-120:]}) + '\n')
    if res['result'] == 'FOUND': print('FOUND', j); break
