#!/usr/bin/env python3
"""Lens CEGAR over a vertex-transitive pool (Weyl orbit / root system): every diametral neighbour y of vertex 0 gives a lens
(points compatible with 0 and y); all lenses NONE => no subset of the pool has chi >= K + 1.  Usage: orbit_lens_drv.py POOL K THR FREE OUT"""
import sys, json, subprocess, os, numpy as np
pool, K, THR, FREE, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
# neighbours of vertex 0: ask nonobtuse_cegar's pool builder via a dry import
src = open('Borsuk/code/nonobtuse_cegar.py').read().split("N = len(V); nrm = np.diag(G)")[0].split("import os as _os")[0]
g = {}; sys.argv = ['x', pool, str(K), '1', '1', str(FREE), str(THR)]; exec(src, g)
G = g['G']; ys = [int(j) for j in np.flatnonzero(G[0] == THR) if j != 0]
res = []
for y in ys:
    env = dict(os.environ, LENSY=str(y))
    r = subprocess.run(['uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', pool, str(K), '1000000', '1', str(FREE), str(THR)], capture_output=True, text=True, timeout=20000, env=env)
    lines = [json.loads(l) for l in r.stdout.split('\n') if l.startswith('{')]
    rr = next((l for l in lines if 'result' in l), {'result': 'ERR'}); res.append(rr['result'])
    if rr['result'] == 'FOUND': break
with open(out, 'a') as f: f.write(json.dumps({'pool': pool, 'THR': THR, 'K': K, 'lenses': len(ys), 'result': 'NONE' if all(x == 'NONE' for x in res) else '/'.join(sorted(set(res)))}) + '\n')
print(json.dumps({'pool': pool, 'lenses': len(ys), 'results': {x: res.count(x) for x in set(res)}}))
