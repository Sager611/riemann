#!/usr/bin/env python3
"""Sub-lens split of one lattice lens (0, y): case z = first neighbour of 0 in S other than y.  All cases NONE => lens NONE.
Usage: d2_sublens.py LAT S Y K OUT"""
import sys, json, subprocess, os, numpy as np
lat, s, ys, K, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
pool = 'latlens:%s:%d:%s' % (lat, s, ys)
src = open('Borsuk/code/nonobtuse_cegar.py').read().split("N = len(V); nrm = np.diag(G)")[0].split("import os as _os\n")[0]
g = {}; sys.argv = ['x', pool, str(K), '1', '1', '0']; exec(src, g)
G, THR, F = g['G'], g['THR'], g['FORCE0']; o, yi = F[0], F[1]
nz = len([j for j in np.flatnonzero(G[o] == THR) if j != yi])
print(json.dumps({'pool': pool, 'lens': len(G), 'cases': nz}), flush=True)
res = []
for zc in range(nz):
    env = dict(os.environ, SUBZ=str(zc))
    r = subprocess.run(['uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', pool, str(K), '4000', '1', '0'], capture_output=True, text=True, timeout=20000, env=env)
    lines = [json.loads(l) for l in r.stdout.split('\n') if l.startswith('{')]
    rr = next((l for l in lines if 'result' in l), {'result': 'ERR'}); res.append(rr['result'])
    with open(out, 'a') as f: f.write(json.dumps({'pool': pool, 'z': zc, 'N': next((l.get('N') for l in lines if 'N' in l), None), 'result': rr['result'], 'iters': rr.get('iters')}) + '\n')
    if rr['result'] == 'FOUND': break
print(json.dumps({'pool': pool, 'cases': nz, 'results': {x: res.count(x) for x in set(res)}}))
